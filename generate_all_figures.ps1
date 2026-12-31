<#
.SYNOPSIS
  Regenerate all 30 manuscript & Supplementary figures in editable SVG, vector PDF, and 600-dpi PNG.
.EXAMPLE
  .\generate_all_figures.ps1
  .\generate_all_figures.ps1 -Only "Fig01,Fig09,FigS18"
  .\generate_all_figures.ps1 -Formats "png,svg,pdf,tif" -Dpi 600
#>
param(
  [string]$Formats = "png,svg,pdf",
  [int]$Dpi = 600,
  [string]$Only = "",
  [string]$RscriptPath = ""
)

$ErrorActionPreference = "Stop"
Set-Location $PSScriptRoot

if (-not $RscriptPath) {
  $cmd = Get-Command Rscript -ErrorAction SilentlyContinue
  if ($cmd) {
    $RscriptPath = $cmd.Source
  } else {
    $cands = Get-ChildItem "C:\Program Files\R\R-*\bin\x64\Rscript.exe" -ErrorAction SilentlyContinue | Sort-Object FullName -Descending
    if ($cands) { $RscriptPath = $cands[0].FullName }
  }
}
if (-not $RscriptPath -or -not (Test-Path $RscriptPath)) {
  throw "Rscript.exe not found. Pass -RscriptPath or add R to PATH."
}

$argList = @("R/run_all_figures.R", "--formats=$Formats", "--dpi=$Dpi")
if ($Only) { $argList += "--only=$Only" }

Write-Host "Using $RscriptPath"
& $RscriptPath @argList
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
