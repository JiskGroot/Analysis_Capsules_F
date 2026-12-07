# Analysis_Capsules — Claude Code Standing Instructions

## Machine paths (never look these up, they are confirmed)
```
MATLAB R2024a  : C:\Program Files\MATLAB\R2024a\bin\matlab.exe
Illustrator    : C:\Program Files\Adobe\Adobe Illustrator 2026\Support Files\Contents\Windows\Illustrator.exe
Repo root      : C:\Users\groot2\Documents\belangrijk\2026\Capsules\Analysis_Capsules-main
Results dir    : C:\Users\groot2\Documents\belangrijk\2026\Capsules\results_thick
```

---

## Fully-automated figure pipeline

When the user asks you to "run the figures", "generate publication figures", "run the pipeline", or anything similar about the thick-N analysis, execute the **full sequence below without asking for confirmation** — you have standing permission for all steps.

### Step 1 — Run MATLAB (generates all 6 vector PDFs)

```powershell
& "C:\Program Files\MATLAB\R2024a\bin\matlab.exe" -batch "cd('C:\Users\groot2\Documents\belangrijk\2026\Capsules\Analysis_Capsules-main'); addpath(genpath('.')); run('analyses_thick_N/exploratory/run_publication_figures.m')"
```

- Wait for exit code 0.  
- If MATLAB errors, read the console output, diagnose the problem in the `.m` files, fix it, and re-run. Do not stop after one failure.
- Success means 6 individual PDFs **and** `all_areas_publication.pdf` exist in the results dir.

### Step 2 — Run Illustrator layout script (adds panel labels, saves .ai files)

```powershell
& "C:\Users\groot2\Documents\belangrijk\2026\Capsules\Analysis_Capsules-main\analyses_thick_N\exploratory\run_and_illustrate.ps1"
```

This script launches Illustrator, runs `illustrator_layout.jsx`, and exits.  
Wait for it to complete.

### Step 3 — Report
Tell the user:
- Which PDFs and `.ai` files were created (list them).
- Any warnings or skipped areas.
- Full path to the master file: `results_thick\publication_figures_MASTER.ai`

---

## Publication figure standards for this project

These apply whenever you edit the plot scripts or the JSX:

| Property | Value |
|---|---|
| Font | Arial throughout |
| Tick labels | 7 pt |
| Axis labels | 8 pt |
| Panel letter (A B C…) | 10 pt bold Arial, top-left corner, 6 pt inset from artboard edge |
| Data line weight | 1.5 pt |
| Reference / zero lines | 0.5 pt, RGB 200 200 200 |
| Target color | #2E64BF (blue) |
| Distractor color | #C7211C (red) |
| Tier thin / medium / thick | #B8B8B8 / #666666 / #0D0D0D |
| Axis box | off |
| Tick direction | out |
| Figure: activity plot | 18 × 22 cm |
| Figure: latency plot | 18 × 14 cm |
| Export format | vector PDF (`ContentType='vector'`) + 300 dpi PNG |

---

## Key scripts

| Script | What it does |
|---|---|
| `analyses_thick_N/exploratory/plot_activity_along_norm.m` | Activity traces (T vs D) per tier × along-position |
| `analyses_thick_N/exploratory/plot_propagation_latency_along.m` | Sigmoid latency fit + propagation speed |
| `analyses_thick_N/exploratory/run_publication_figures.m` | **Runner** — loops V1/V4/IT, calls both above, builds combined PDF |
| `analyses_thick_N/exploratory/illustrator_layout.jsx` | Illustrator automation — opens PDFs, adds panel letters, saves .ai |
| `analyses_thick_N/exploratory/run_and_illustrate.ps1` | PowerShell orchestrator — launches MATLAB then Illustrator |

Both plot scripts accept `AREA` (and other params) as workspace variables so the runner can drive them without re-running the full config section.

---

## Illustrator notes

- Illustrator is launched via Windows COM (`Illustrator.Application`).
- The JSX script runs synchronously from PowerShell via `$ai.DoJavaScriptFile(path)`.
- If Illustrator is already open, the COM call attaches to the running instance.
- The master file (`publication_figures_MASTER.ai`) is a single artboard-per-figure document you can hand to a journal or collaborator.

---

## Error handling rules

- **MATLAB crash / error**: fix the offending `.m` line, re-run Step 1 only.
- **Illustrator COM timeout**: wait 15 s and retry once; if still failing, restart Illustrator manually and re-run Step 2.
- **Missing PDF**: re-run Step 1 for the specific area by setting `AREA` and running the individual scripts.
- Never delete existing `.ai` or `.pdf` files without confirming with the user.
