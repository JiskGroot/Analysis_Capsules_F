// region_layout.jsx
// Opens the exact-size PDFs written by region_figures.m and saves each as an
// editable Illustrator file (.ai) plus a 300 dpi preview PNG. Panel letters and
// all artwork are already in the PDFs (vector), so nothing is redrawn here.
// Run via: $ai.DoJavaScriptFile("path/to/this/file")  (returns a log string)

#target illustrator

var ROOT = "C:/Users/groot2/Documents/belangrijk/2026/Capsules/";
var JOBS = [
    ["results_thick/region_fig/",   ["region_Fig1_N", "region_Fig2_N", "region_ED3_regions", "region_ED4_IT"]],
    ["results_thick_F/region_fig/", ["region_ED1_F", "region_ED2_F"]]
];

function saveAll(doc, base) {
    var ai = new IllustratorSaveOptions();
    ai.compressed = true; ai.pdfCompatible = true; ai.embedLinkedFiles = true;
    doc.saveAs(new File(base + ".ai"), ai);
    var png = new ExportOptionsPNG24();
    png.antiAliasing = true; png.transparency = false; png.artBoardClipping = true;
    png.horizontalScale = 300 / 72 * 100; png.verticalScale = 300 / 72 * 100;
    doc.exportFile(new File(base + "_preview.png"), ExportType.PNG24, png);
    doc.close(SaveOptions.DONOTSAVECHANGES);
}

var prevUIL = app.userInteractionLevel;
app.userInteractionLevel = UserInteractionLevel.DONTDISPLAYALERTS;
var log = [];
try {
    app.preferences.PDFFileOptions.pDFCropToBox = PDFBoxType.PDFMEDIABOX;
    app.preferences.PDFFileOptions.pageToOpen = 1;
    for (var j = 0; j < JOBS.length; j++) {
        for (var k = 0; k < JOBS[j][1].length; k++) {
            var base = ROOT + JOBS[j][0] + JOBS[j][1][k];
            var f = new File(base + ".pdf");
            if (!f.exists) { log.push("missing " + base + ".pdf"); continue; }
            var doc = app.open(f);
            saveAll(doc, base);
            log.push("saved " + base + ".ai");
        }
    }
} catch (err) {
    log.push("ERROR line " + err.line + ": " + err.message);
} finally {
    app.userInteractionLevel = prevUIL;
}
log.join("\n");
