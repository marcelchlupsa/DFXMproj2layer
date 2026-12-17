# Run in a fresh PowerShell process, as in .vscode/tasks.json.
param(
    [Parameter(Mandatory)]
    [ValidateSet('Setup', 'Orange', 'Darling', 'Check', 'Compatibility')]
    [string]$Action,
    [string]$Workflow
)
$ErrorActionPreference = 'Stop'
Set-Location -LiteralPath $PSScriptRoot

# Keep tools, temporary files and common Python caches inside the workspace.
$local = Join-Path $PSScriptRoot '.dfxm'
$uv = Join-Path $local 'uv.exe'
$env:UV_NO_CONFIG = '1'
$env:UV_CACHE_DIR = "$local\cache"
$env:UV_PYTHON_INSTALL_DIR = "$local\python"
$env:UV_PYTHON_NO_REGISTRY = '1'
$env:UV_PYTHON_INSTALL_BIN = '0'
$env:UV_PYTHON_PREFERENCE = 'only-managed'
$env:UV_LINK_MODE = 'copy'
$env:PYTHONNOUSERSITE = '1'
$env:PYTHONPATH = $null
$env:PYTHONHOME = $null
$env:PYTHON_HISTORY = "$local\history"
$env:TMP = $env:TEMP = "$local\tmp"
$env:MPLCONFIGDIR = "$local\mpl"
$env:NUMBA_CACHE_DIR = "$local\numba"
$env:XDG_CACHE_HOME = "$local\cache"
$env:XDG_CONFIG_HOME = "$local\config"
$env:APPDATA = "$local\roaming"
$env:LOCALAPPDATA = "$local\appdata"
$env:HOME = $env:USERPROFILE = "$local\home"

function Install-LocalUv {
    # Extract only uv.exe from the pinned Windows x64 wheel, without running an installer.
    $url = 'https://files.pythonhosted.org/packages/94/5d/f8905f9af5cd46af2a688b2246dbb5a4d95b8557eeffd7f241e037659d9e/uv-0.11.14-py3-none-win_amd64.whl'
    $expected = 'f0a8b58b38e984241bca5d7a5a47bf9ffe1ca2ab392a640887db8a04c4a9ec95'
    Write-Host 'Downloading uv 0.11.14 from PyPI...'
    $client = [Net.WebClient]::new()
    try { $bytes = $client.DownloadData($url) }
    catch { throw "Could not download uv from PyPI. $($_.Exception.GetBaseException().Message)" }
    finally { $client.Dispose() }

    $hash = [Security.Cryptography.SHA256]::Create()
    try { $actual = [BitConverter]::ToString($hash.ComputeHash($bytes)).Replace('-', '') }
    finally { $hash.Dispose() }
    if ($actual -ne $expected) { throw 'Unexpected uv checksum. Stopping before extraction.' }

    Add-Type -AssemblyName System.IO.Compression, System.IO.Compression.FileSystem
    $archive = [IO.Compression.ZipArchive]::new([IO.MemoryStream]::new($bytes))
    try {
        $entry = $archive.Entries | Where-Object Name -eq 'uv.exe'
        if (@($entry).Count -ne 1) { throw 'The verified wheel did not contain the expected uv.exe.' }
        [void][IO.Directory]::CreateDirectory($local)
        [IO.Compression.ZipFileExtensions]::ExtractToFile($entry, $uv, $false)
    } finally { $archive.Dispose() }
}

function Invoke-LocalUv {
    & $uv @args
    if ($LASTEXITCODE -ne 0) { throw "uv failed with exit code $LASTEXITCODE." }
}

function Get-ProjectPython([string]$Name) {
    $python = "$PSScriptRoot\.venv-$Name\Scripts\python.exe"
    if (-not (Test-Path -LiteralPath $python -PathType Leaf)) {
        throw "Missing $Name environment. Run the DFXM setup task first."
    }
    return $python
}

function Test-Environment([string]$Name) {
    $python = Get-ProjectPython $Name
    Invoke-LocalUv pip check --python $python
    if ($Name -eq 'darfix') {
        & $python -c "import darfix, orangecanvas, ewoksorange; from importlib.metadata import distribution; d = distribution('darfix'); next(e for e in d.entry_points if e.name == 'darfix').load(); print('Darfix', d.version, 'and Orange Canvas imports OK')"
    } else {
        & $python -c "import darling, darling.properties, h5py, numba; from importlib.metadata import version; print('DARLING', version('darling-pypi'), 'imports OK')"
    }
    if ($LASTEXITCODE -ne 0) { throw "Import test failed for $Name." }
}

if ($Action -eq 'Setup' -and -not (Test-Path -LiteralPath $uv -PathType Leaf)) {
    Install-LocalUv
}
if (-not (Test-Path -LiteralPath $uv -PathType Leaf)) {
    throw 'Local tools are missing. Run the DFXM setup task first.'
}
foreach ($dir in @($env:TEMP, $env:HOME, $env:APPDATA, $env:LOCALAPPDATA)) {
    [void][IO.Directory]::CreateDirectory($dir)
}

switch ($Action) {
    'Setup' {
        Invoke-LocalUv python install 3.11 --no-bin --no-registry
        $failures = @()
        foreach ($name in @('darfix', 'darling')) {
            try {
                $venv = "$PSScriptRoot\.venv-$name"
                if (Test-Path -LiteralPath $venv) {
                    Write-Host "Leaving existing $venv untouched and checking it."
                } else {
                    Invoke-LocalUv venv --python 3.11 --managed-python $venv
                    $python = Get-ProjectPython $name
                    Invoke-LocalUv pip install --python $python -r "requirements-$name.txt"
                }
                Test-Environment $name
            } catch {
                Write-Warning "$name setup failed. $_"
                $failures += $name
            }
        }
        if ($failures.Count) { throw "Setup incomplete for $($failures -join ', ')." }
    }
    'Check' {
        Test-Environment 'darfix'
        Test-Environment 'darling'
    }
    'Compatibility' {
        $python = Get-ProjectPython 'darfix'
        Invoke-LocalUv pip compile --python $python requirements-darfix.txt requirements-darling.txt
        Write-Host 'Joint dependency resolution passed. Runtime compatibility is still untested.'
    }
    'Orange' {
        $python = Get-ProjectPython 'darfix'
        $launcher = Join-Path (Split-Path -Parent $python) 'darfix.exe'
        if ($Workflow) { & $launcher $Workflow } else { & $launcher }
        exit $LASTEXITCODE
    }
    'Darling' {
        $python = Get-ProjectPython 'darling'
        & $python -i -c "import darling; print('DARLING ready. Type exit() to close.')"
        exit $LASTEXITCODE
    }
}
