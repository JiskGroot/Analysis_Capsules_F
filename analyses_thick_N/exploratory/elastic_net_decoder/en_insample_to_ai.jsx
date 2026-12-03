// en_insample_to_ai.jsx
// Opens the in-sample elastic-net figure PDF (en_insample_figure.m) in RGB and saves an
// editable Illustrator file next to it. Run via $ai.DoJavaScriptFile(path).
#target illustrator
var BASE = "C:/Users/groot2/Documents/belangrijk/2026/Capsules/results_thick/elastic_net_decoder/en_insample_NF_Fsnr0.3";
function run() {
    app.userInteractionLevel = UserInteractionLevel.DONTDISPLAYALERTS;
    app.preferences.PDFFileOptions.pDFCropToBox = PDFBoxType.PDFMEDIABOX;
    app.preferences.PDFFileOptions.pageToOpen = 1;
    var src = new File(BASE + ".pdf");
    if (!src.exists) return "missing " + src.fsName;
    var doc = app.open(src, DocumentColorSpace.RGB);
    var opt = new IllustratorSaveOptions();
    opt.compressed = true; opt.pdfCompatible = true; opt.embedLinkedFiles = true;
    doc.saveAs(new File(BASE + ".ai"), opt);
    doc.close(SaveOptions.DONOTSAVECHANGES);
    return "saved " + BASE + ".ai";
}
run();
