// en_nature_to_ai.jsx
// Converts the elastic-net Nature figure PDFs (en_nature_figure.m) to editable
// Illustrator files: opens each exact-size PDF in RGB and saves <name>.ai next
// to it. Panel letters are already in the PDFs; clipping masks are kept (the
// time courses extend beyond the axes).
// Run via: $ai.DoJavaScriptFile("path/to/this/file")  (returns a log string)

#target illustrator

var ROOT = "C:/Users/groot2/Documents/belangrijk/2026/Capsules/";
var FILES = [
    "results_thick/elastic_net_decoder/en_nature_N_margin",
    "results_thick/elastic_net_decoder/en_nature_N_strict",
    "results_thick/elastic_net_decoder/en_nature_ED_selection",
    "results_thick_F/elastic_net_decoder/en_nature_F_margin",
    "results_thick_F/elastic_net_decoder/en_nature_F_strict"
];

function run() {
    var log = [];
    app.userInteractionLevel = UserInteractionLevel.DONTDISPLAYALERTS;
    app.preferences.PDFFileOptions.pDFCropToBox = PDFBoxType.PDFMEDIABOX;
    app.preferences.PDFFileOptions.pageToOpen = 1;
    for (var i = 0; i < FILES.length; i++) {
        var base = ROOT + FILES[i];
        var src = new File(base + ".pdf");
        if (!src.exists) { log.push("missing " + src.fsName); continue; }
        var doc = app.open(src, DocumentColorSpace.RGB);
        var opt = new IllustratorSaveOptions();
        opt.compressed = true; opt.pdfCompatible = true; opt.embedLinkedFiles = true;
        doc.saveAs(new File(base + ".ai"), opt);
        doc.close(SaveOptions.DONOTSAVECHANGES);
        log.push("saved " + base + ".ai");
    }
    return log.join("\n");
}
run();
