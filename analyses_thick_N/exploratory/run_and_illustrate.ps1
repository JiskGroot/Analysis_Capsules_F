# run_and_illustrate.ps1
# Full pipeline: MATLAB figure generation -> Illustrator layout + .ai export
# Safe to run repeatedly; existing files are overwritten.

$ErrorActionPreference = "Stop"

$MATLAB_EXE  = "C:\Program Files\MATLAB\R2024a\bin\matlab.exe"
$AI_EXE      = "C:\Program Files\Adobe\Adobe Illustrator 2026\Support Files\Contents\Windows\Illustrator.exe"
$REPO        = "C:\Users\groot2\Documents\belangrijk\2026\Capsules\Analysis_Capsules-main"
$JSX         = "$REPO\analyses_thick_N\exploratory\illustrator_layout.jsx"
$RESULTS     = "C:\Users\groot2\Documents\belangrijk\2026\Capsules\results_thick"

# ============================================================
# STEP 1 — MATLAB
# ============================================================
Write-Host ""
Write-Host "===== STEP 1: Running MATLAB pipeline =====" -ForegroundColor Cyan

$matlabCmd = "cd('$($REPO -replace '\\','/')'); addpath(genpath('.')); run('analyses_thick_N/exploratory/run_publication_figures.m'); exit"

Write-Host "Launching: matlab -batch ..."
$proc = Start-Process -FilePath $MATLAB_EXE `
    -ArgumentList "-batch", $matlabCmd `
    -NoNewWindow -Wait -PassThru

if ($proc.ExitCode -ne 0) {
    Write-Host "MATLAB exited with code $($proc.ExitCode). Check the console output above." -ForegroundColor Red
    exit 1
}

# Verify expected outputs exist
$expectedPDFs = @(
    "$RESULTS\activity_along_V1_snr0p70.pdf",
    "$RESULTS\activity_along_V4_snr0p70.pdf",
    "$RESULTS\activity_along_IT_snr0p70.pdf",
    "$RESULTS\propagation_latency_V1_snr0p70.pdf",
    "$RESULTS\propagation_latency_V4_snr0p70.pdf",
    "$RESULTS\propagation_latency_IT_snr0p70.pdf",
    "$RESULTS\all_areas_publication.pdf"
)

$missing = $expectedPDFs | Where-Object { -not (Test-Path $_) }
if ($missing) {
    Write-Host "Missing output files:" -ForegroundColor Red
    $missing | ForEach-Object { Write-Host "  $_" -ForegroundColor Red }
    exit 1
}

Write-Host "MATLAB done. All 7 PDFs verified." -ForegroundColor Green

# ============================================================
# STEP 2 — ILLUSTRATOR
# ============================================================
Write-Host ""
Write-Host "===== STEP 2: Running Illustrator layout script =====" -ForegroundColor Cyan

# Try to attach to a running instance first, otherwise launch Illustrator
$ai = $null
try {
    $ai = [Runtime.InteropServices.Marshal]::GetActiveObject("Illustrator.Application")
    Write-Host "Attached to running Illustrator instance."
} catch {
    Write-Host "Launching Illustrator..."
    Start-Process -FilePath $AI_EXE
    # Poll until COM server is ready (up to 45 s)
    $waited = 0
    while ($waited -lt 45) {
        Start-Sleep -Seconds 3
        $waited += 3
        try {
            $ai = [Runtime.InteropServices.Marshal]::GetActiveObject("Illustrator.Application")
            break
        } catch {}
    }
    if (-not $ai) {
        Write-Host "Illustrator COM did not become available in 45 s." -ForegroundColor Red
        exit 1
    }
    Write-Host "Illustrator ready."
}

Write-Host "Running JSX: $JSX"
$ai.DoJavaScriptFile($JSX)

# ============================================================
# STEP 3 — Report
# ============================================================
Write-Host ""
Write-Host "===== Done =====" -ForegroundColor Green
Write-Host ""
Write-Host "Individual vector PDFs (open in Illustrator or print direct):"
$expectedPDFs[0..5] | ForEach-Object { Write-Host "  $_" }
Write-Host ""
Write-Host "Individual .ai files (fully editable):"
@("V1","V4","IT") | ForEach-Object {
    Write-Host "  $RESULTS\${_}_activity_pub.ai"
    Write-Host "  $RESULTS\${_}_latency_pub.ai"
}
Write-Host ""
Write-Host "Master Illustrator file (all 6 panels, grid layout):"
Write-Host "  $RESULTS\publication_figures_MASTER.ai" -ForegroundColor Yellow
Write-Host ""
