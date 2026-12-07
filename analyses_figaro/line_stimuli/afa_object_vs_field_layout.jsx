// afa_object_vs_field_layout.jsx
// Finishes the axis / RF figure (afa_object_vs_field_figure.m) in Illustrator:
//   * opens AFA_object_vs_field.pdf (exact 183 mm page from MATLAB)
//   * removes MATLAB's white page rectangle and releases clipping masks so every
//     element is directly editable
//   * adds Nature-style panel letters a-g (8 pt bold Arial, lowercase)
//   * saves AFA_object_vs_field.ai, AFA_object_vs_field_final.pdf and a 300 dpi PNG preview
// Run via: $ai.DoJavaScriptFile("path/to/this/file")  (returns a log string)

#target illustrator

var DIR  = "C:/Users/groot2/Documents/belangrijk/2026/Capsules/results/attentional_field/pub/object_vs_field/";
var NAME = "AFA_object_vs_field";
var MM   = 2.834645669;
// panel letter positions [letter, x, y] in mm from the top-left of the page
// (afa_object_vs_field_figure.m: top row axes at 6.75 / 11.75 / 15.4 cm, bottom row 1.25 / 7.0 / 12.55 cm)
var LETTERS = [["a", 1.5, 3.2], ["b", 59.0, 3.2], ["c", 106.0, 3.2], ["d", 145.0, 3.2],
               ["e", 1.5, 59.0], ["f", 59.0, 59.0], ["g", 116.5, 63.0]];

var LOG = [];
function log(s) { LOG.push(s); }

function font(name) { try { return app.textFonts.getByName(name); } catch (e) { return app.textFonts[0]; } }

function releaseClips(container) {
    // release clipping groups recursively (delete the clip paths, keep the art)
    for (var i = container.groupItems.length - 1; i >= 0; i--) {
        var g = container.groupItems[i];
        if (g.clipped) {
            var clips = [];
            for (var j = 0; j < g.pathItems.length; j++) if (g.pathItems[j].clipping) clips.push(g.pathItems[j]);
            try { g.clipped = false; } catch (e) {}
            for (var j2 = 0; j2 < clips.length; j2++) { try { clips[j2].remove(); } catch (e2) {} }
        }
        releaseClips(g);
    }
}

function removePageRect(doc, AB) {
    // MATLAB writes a white, unstroked rectangle the size of the page
    var w = AB[2] - AB[0], h = AB[1] - AB[3], n = 0;
    for (var i = doc.pathItems.length - 1; i >= 0; i--) {
        var p = doc.pathItems[i], b = p.geometricBounds;
        if (p.filled && !p.stroked && Math.abs((b[2] - b[0]) - w) < 2 && Math.abs((b[1] - b[3]) - h) < 2) {
            var c = p.fillColor, white = false;
            if (c.typename === "RGBColor") white = c.red > 250 && c.green > 250 && c.blue > 250;
            else if (c.typename === "CMYKColor") white = c.cyan + c.magenta + c.yellow + c.black < 1;
            else if (c.typename === "GrayColor") white = c.gray < 1;
            if (white) { p.remove(); n++; }
        }
    }
    return n;
}

app.coordinateSystem = CoordinateSystem.DOCUMENTCOORDINATESYSTEM;
var prevUIL = app.userInteractionLevel;
app.userInteractionLevel = UserInteractionLevel.DONTDISPLAYALERTS;
try {
    app.preferences.PDFFileOptions.pDFCropToBox = PDFBoxType.PDFMEDIABOX;
    app.preferences.PDFFileOptions.pageToOpen = 1;
    for (var d = app.documents.length - 1; d >= 0; d--) {
        if (app.documents[d].name.indexOf(NAME) === 0) app.documents[d].close(SaveOptions.DONOTSAVECHANGES);
    }
    var doc = app.open(new File(DIR + NAME + ".pdf"));
    var AB = doc.artboards[0].artboardRect;
    log("page " + ((AB[2] - AB[0]) / MM).toFixed(1) + " x " + ((AB[1] - AB[3]) / MM).toFixed(1) + " mm");
    log("removed page rects: " + removePageRect(doc, AB));
    for (var L = 0; L < doc.layers.length; L++) releaseClips(doc.layers[L]);
    doc.layers[0].name = "Plots";

    var lay = doc.layers.add();
    lay.name = "Panel letters";
    var ARIAL_B = font("Arial-BoldMT");
    for (var k = 0; k < LETTERS.length; k++) {
        var tf = lay.textFrames.add();
        tf.contents = LETTERS[k][0];
        var ca = tf.textRange.characterAttributes;
        ca.size = 8; ca.textFont = ARIAL_B;
        var blk = new RGBColor(); blk.red = 0; blk.green = 0; blk.blue = 0; ca.fillColor = blk;
        var b = tf.geometricBounds;
        tf.translate(AB[0] + LETTERS[k][1] * MM - b[0], AB[1] - LETTERS[k][2] * MM - (b[1] + b[3]) / 2);
    }

    var ai = new IllustratorSaveOptions();
    ai.compressed = true; ai.pdfCompatible = true; ai.embedLinkedFiles = true;
    doc.saveAs(new File(DIR + NAME + ".ai"), ai);

    var pdf = new PDFSaveOptions();
    pdf.compatibility = PDFCompatibility.ACROBAT7; pdf.preserveEditability = false;
    doc.saveAs(new File(DIR + NAME + "_final.pdf"), pdf);

    var png = new ExportOptionsPNG24();
    png.antiAliasing = true; png.transparency = false; png.artBoardClipping = true;
    png.horizontalScale = 300 / 72 * 100; png.verticalScale = 300 / 72 * 100;
    doc.exportFile(new File(DIR + NAME + "_final_preview.png"), ExportType.PNG24, png);

    doc.close(SaveOptions.DONOTSAVECHANGES);
    app.open(new File(DIR + NAME + ".ai"));
    log("saved " + NAME + ".ai, " + NAME + "_final.pdf, " + NAME + "_final_preview.png");
} catch (e) {
    log("ERROR: " + e + " (line " + e.line + ")");
}
app.userInteractionLevel = prevUIL;
LOG.join("\n");
