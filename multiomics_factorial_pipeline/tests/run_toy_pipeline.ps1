param(
    [string]$Rscript = "D:\SFCode\SFR\R\bin\Rscript.exe",
    [switch]$IncludeRNA
)

$ErrorActionPreference = "Stop"
$ProjectRoot = Split-Path -Parent $PSScriptRoot
$Config = Join-Path $PSScriptRoot "toy_config.json"

if (-not (Test-Path -LiteralPath $Rscript)) {
    $RCommand = Get-Command Rscript -ErrorAction SilentlyContinue
    if (-not $RCommand) { throw "Rscript not found. Pass -Rscript with its full path." }
    $Rscript = $RCommand.Source
}

Push-Location $ProjectRoot
try {
    python scripts/00_build_sample_manifest.py --config $Config
    & $Rscript scripts/01_factorial_metabolome.R --config $Config
    & $Rscript scripts/03_factorial_16s.R --config $Config
    if ($IncludeRNA) { & $Rscript scripts/02_factorial_rnaseq.R --config $Config }
    & $Rscript scripts/04_pathway_effect_summary.R --config $Config
    & $Rscript scripts/05_multiomics_effect_integration.R --config $Config
    & $Rscript scripts/06_make_main_figures.R --config $Config
} finally {
    Pop-Location
}

Write-Host "Toy pipeline completed. Inspect results/ and data_intermediate/."
