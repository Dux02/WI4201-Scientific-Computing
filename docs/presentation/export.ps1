param()
$ErrorActionPreference = 'Stop'
$Slides = Join-Path $PSScriptRoot 'slides.md'
$Html = Join-Path $PSScriptRoot 'slides.html'
$Pdf = Join-Path $PSScriptRoot 'slides.pdf'
& npx.cmd --yes @marp-team/marp-cli $Slides --output $Html
if ($LASTEXITCODE -ne 0) { throw 'Marp HTML export failed. Check Node.js and npm registry access.' }
& npx.cmd --yes @marp-team/marp-cli $Slides --pdf --allow-local-files --output $Pdf
if ($LASTEXITCODE -ne 0) { throw 'Marp PDF export failed. Check Chrome or Edge is installed.' }
Write-Host "Exported $Html"
Write-Host "Exported $Pdf"
