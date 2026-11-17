param(
    [string]$Python = "python"
)

$ErrorActionPreference = "Stop"

# Resolve paths relative to this script, even when invoked from another folder.
$VenvPython = Join-Path $PSScriptRoot ".venv\Scripts\python.exe"
$Requirements = Join-Path $PSScriptRoot "requirements.txt"

& $Python -c "import sys; sys.exit(0 if sys.version_info >= (3, 10) else 1)"
if ($LASTEXITCODE -ne 0) {
    throw "Python 3.10 or later is required. Use -Python to select an interpreter."
}

if (-not (Test-Path -LiteralPath $VenvPython)) {
    & $Python -m venv (Join-Path $PSScriptRoot ".venv")
    if ($LASTEXITCODE -ne 0) {
        throw "Failed to create the virtual environment."
    }
}

& $VenvPython -m pip install -r $Requirements
if ($LASTEXITCODE -ne 0) {
    throw "Failed to install requirements. Check the pip output above."
}

Write-Host 'Setup complete. From the repository folder, run:'
Write-Host '.\.venv\Scripts\python.exe -m src.main'
