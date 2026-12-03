// width_main_to_ai.jsx
// Opens Fig_width_main.pdf (width_main_figure.m) in RGB and saves an editable Illustrator
// file next to it. Run via $ai.DoJavaScriptFile(path).
#target illustrator
var BASE = "C:/Users/groot2/Documents/belangrijk/2026/Capsules/results_thick/main_width_figure/Fig_width_main";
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
