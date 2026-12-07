# run_fig4_illustrator.ps1
# Runs fig4_layout.jsx in Illustrator (attaches to a running instance or
# starts one) -> results\fig4\fig4.ai, fig4.pdf, fig4.png.
# Needs fig4_nature_ai.m and fig4_stim_schematic.m outputs (run_fig4.m).
$AI_EXE = "C:\Program Files\Adobe\Adobe Illustrator 2026\Support Files\Contents\Windows\Illustrator.exe"
$JSX = Join-Path $PSScriptRoot "fig4_layout.jsx"
$ai = $null
try { $ai = [Runtime.InteropServices.Marshal]::GetActiveObject("Illustrator.Application") } catch {
    Start-Process -FilePath $AI_EXE
    $waited = 0
    while ($waited -lt 90) {
        Start-Sleep -Seconds 3; $waited += 3
        try { $ai = [Runtime.InteropServices.Marshal]::GetActiveObject("Illustrator.Application"); break } catch {}
    }
}
if (-not $ai) { Write-Host "Illustrator COM not available" -ForegroundColor Red; exit 1 }
$ai.DoJavaScriptFile($JSX)
