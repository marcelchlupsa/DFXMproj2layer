"""Local browser for synthetic and experimental S05 Sudoku workbenches."""
import argparse
from datetime import datetime, timezone
import errno
from functools import cached_property
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import os
from pathlib import Path
import re
import socket
import sys
from threading import Lock, Timer
from uuid import uuid4
import webbrowser

ROOT = Path(__file__).resolve().parents[1]
if Path(sys.executable).absolute() != ROOT/".venv-darling/Scripts/python.exe":
    raise SystemExit("Use the project .venv-darling interpreter")
for env, leaf in (("TEMP","tmp"),("TMP","tmp"),("MPLCONFIGDIR","mpl"),
                  ("NUMBA_CACHE_DIR","numba"),("XDG_CACHE_HOME","cache")):
    path = ROOT/".dfxm"/leaf
    if path.resolve() != path:
        raise SystemExit("Unexpected cache path")
    path.mkdir(exist_ok=True,parents=True)
    os.environ[env] = str(path)
os.environ.update(OPENBLAS_NUM_THREADS="1",NUMBA_NUM_THREADS="4",MPLBACKEND="Agg")
sys.path.insert(0,str(ROOT/"experiments"))
from sudoku_scene import Scene, DEFAULT, RULES, RUNS, config, local, verify, packed, key

UI = ROOT/"experiments/workbench"
SESSIONS = RUNS/"workbench-sessions"
VERSION = "sudoku-workbench-1.2"
LOCK = Lock()


def bounded(x,a,b,integer=False):
    if type(x) not in ((int,) if integer else (int,float)) or not a <= x <= b:
        raise ValueError("Invalid selection")
    return x


class Workspace:
    def __init__(self):
        self.scene = None
        self.strip = None
        self.pct_strip = None

    @cached_property
    def source(self):
        return verify()

    def call(self,route,data):
        if route in ("/s05/run","/s05/view"):
            from s05_views import Explorer
            from s05_sudoku import Strip, PRESETS, validate_selection, PCT_LEVELS
            cut = data.get("cut",0.)
            if type(cut) not in (float,int) or cut not in PCT_LEVELS:
                raise ValueError("Invalid PCT choice")
            strength = data["strength"]
            layers = validate_selection(data["layers"],strength)
            if self.strip is None:
                strip = Strip()
                strip.load_reference()
                strip.prepare()
                self.explorer = Explorer(strip)
                self.strip = strip
            if cut and (self.pct_strip is None or self.pct_strip.cut!=cut):
                self.pct_explorer = self.pct_strip = None
                model = self.strip.constrained(cut)
                self.pct_explorer = Explorer(model)
                self.pct_strip = model
            strip,explorer = (self.pct_strip,self.pct_explorer) if cut else (self.strip,self.explorer)
            if route == "/s05/view":
                return explorer.view(data)
            choices = PRESETS if data.get("sweep") is True else [layers]
            answers = []
            for choice in choices:
                solution = explorer.replay(choice,strength) if choice==choices[-1] else None
                report,owner,cost = strip.comparison(choice,strength,solution=solution)
                report["p05"] = strip.p05(owner,cost)
                answers.append(report)
            return answers
        if route == "/init":
            return dict(defaults=DEFAULT, rules=RULES, key=packed(key()), source=self.source)
        if route == "/sessions":
            return sorted((p.stem for p in local(SESSIONS).glob("*.json")
                           if re.fullmatch(r"[0-9T-]+[a-f0-9]{8}",p.stem)
                           and json.loads(local(p).read_text(encoding="utf8")).get("version")==VERSION),
                          reverse=True)
        if route == "/load":
            name = data["name"]
            if not re.fullmatch(r"[0-9T-]+[a-f0-9]{8}",name):
                raise ValueError("Invalid session name")
            record = json.loads(local(SESSIONS/(name+".json")).read_text(encoding="utf8"))
            if record["version"] != VERSION or record["source"] != self.source:
                raise ValueError("Session version or inputs changed")
            return record["state"]
        if route not in ("/view","/save","/optimize"):
            raise ValueError("Unknown action")
        _ = self.source  # Verify the synthetic archive before direct API calls too.
        opts,rules = config(data["config"],DEFAULT),config(data["rules"],RULES)
        if route == "/optimize":
            if opts["scene"] != "cylinder" or opts["bin"] != 4:
                raise ValueError("Optimize the 4×4 beta-only cylinder")
            penalty = None if data["penalty"] is None else bounded(data["penalty"],0,10)
            rules.update(continuation="lines",cycles=3)
        refresh = self.scene is None or opts != self.scene.cfg
        if refresh:
            self.scene = Scene(opts)
        scene = self.scene
        rebuild = refresh or scene.policy != rules
        scene.configure(rules)
        if route == "/optimize":
            from sudoku_tuning import tune
            return tune(scene.solver,scene.labels,scene.centers,penalty)
        ray = bounded(data["ray"],0,len(scene.paths)-1,True)
        depth = bounded(data["depth"],0,len(scene.d)-1,True)
        height = bounded(data["height"],-50,50)
        thickness = bounded(data["thickness"],.25,5)
        scene.solver.seek(bounded(data["cursor"],0,162,True))
        if route == "/save":
            name = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S-")+uuid4().hex[:8]
            local(SESSIONS).mkdir(exist_ok=True)
            state = {k:data[k] for k in ("ray","depth","height","thickness","display","peak","truth")}
            state.update(config=opts,rules=rules,cursor=len(scene.solver.history))
            record = dict(version=VERSION,source=self.source,state=state,log=scene.solver.history)
            with local(SESSIONS/(name+".json")).open("x",encoding="utf8") as f:
                json.dump(record,f,ensure_ascii=False,allow_nan=False,indent=2)
            return dict(name=name)
        answer = dict(inspect=scene.inspect(ray,data["truth"]),state=scene.state(depth))
        if rebuild or data.get("overview"):
            answer["overview"] = scene.overview()
        if refresh or data.get("sheet"):
            answer["sheet"] = scene.sheet(height,thickness)
        return answer


class Handler(BaseHTTPRequestHandler):
    def send(self,kind,body,code=200):
        self.send_response(code)
        self.send_header("Cache-Control","no-store")
        self.send_header("Content-Type",kind)
        self.send_header("X-Content-Type-Options","nosniff")
        self.send_header("Content-Security-Policy","default-src 'self'; style-src 'self' 'unsafe-inline'; frame-ancestors 'none'")
        self.send_header("Content-Length",str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self):
        if self.path == "/favicon.ico":
            self.send("image/x-icon", b"", 204)
            return
        files = {"/s05-views.js":("s05-views.js","text/javascript"),
                 "/s05-constraints.svg":("s05-constraints.svg","image/svg+xml"),
                 "/s05":("s05.html","text/html"),"/s05.js":("s05.js","text/javascript"),
                 "/":("index.html","text/html"),"/app.js":("app.js","text/javascript"),
                 "/style.css":("style.css","text/css")}
        if self.path not in files:
            self.send_error(404)
            return
        filename,mime = files[self.path]
        self.send(mime+"; charset=utf-8",local(UI/filename).read_bytes())

    def do_POST(self):
        host = f"127.0.0.1:{self.server.server_port}"
        if (self.headers.get("Host") != host or self.headers.get("Origin") != "http://"+host
                or self.headers.get_content_type() != "application/json"):
            self.send_error(403)
            return
        try:
            size = int(self.headers.get("Content-Length",0))
            if not 0 < size <= 16384:
                raise ValueError("Request too large")
            data = json.loads(self.rfile.read(size))
            with LOCK:
                result = self.server.workspace.call(self.path,data)
                body = json.dumps(result,allow_nan=False).encode()
        except Exception as exc:
            import traceback
            traceback.print_exc()
            self.send("application/json",json.dumps({"error":str(exc)}).encode(),400)
            return
        self.send("application/json",body)


class LocalServer(ThreadingHTTPServer):
    # On Windows SO_REUSEADDR can bind a port already serving another app.
    allow_reuse_address = sys.platform != "win32"

    def server_bind(self):
        if hasattr(socket, "SO_EXCLUSIVEADDRUSE"):
            self.socket.setsockopt(socket.SOL_SOCKET, socket.SO_EXCLUSIVEADDRUSE, 1)
        super().server_bind()


def start_server(port, s05):
    # Prefer a stable browser origin for S05 saved views. Never reuse a
    # listener we did not start, even if it answers on the expected port.
    try:
        return LocalServer(("127.0.0.1",port),Handler)
    except OSError as exc:
        if not s05 or not port or (exc.errno != errno.EADDRINUSE and getattr(exc,"winerror",0) != 10013):
            raise
        print(f"Port {port} is busy. Using a temporary port with separate browser storage.",flush=True)
        return LocalServer(("127.0.0.1",0),Handler)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--port",type=int,default=8765)
    parser.add_argument("--open",action=argparse.BooleanOptionalAction,default=False)
    parser.add_argument("--s05",action="store_true",help="Start on the experimental S05 page")
    args = parser.parse_args()
    with start_server(args.port,args.s05) as server:
        server.workspace = Workspace()
        url = f"http://127.0.0.1:{server.server_port}/" + ("s05" if args.s05 else "")
        print("S05" if args.s05 else "Synthetic","Sudoku workbench",url,"  Ctrl+C to stop",flush=True)
        if args.open:
            Timer(.3,webbrowser.open,args=(url,)).start()
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass
