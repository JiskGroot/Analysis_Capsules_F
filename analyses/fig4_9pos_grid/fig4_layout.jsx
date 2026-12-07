// fig4_layout.jsx
// Finishes Fig. 4 in Illustrator from the MATLAB data layer:
//   * opens results/fig4/fig4_ai_raw.pdf (exact 183 x 183 mm, fig4_nature_ai.m)
//   * typography: Arial throughout, true minus signs and en dashes
//   * places the example stimuli (fig4_stim_schematic.m) and draws the 9 RF
//     positions on the 9-position stimulus (positions from fig4_ai_meta.js)
//   * saves fig4.ai, fig4.pdf and a 300 dpi fig4.png
// Run via: $ai.DoJavaScriptFile("path/to/this/file")  (returns a log string)

#target illustrator

var DIR = "C:/Users/groot2/Documents/belangrijk/2026/Capsules/results/fig4/";
var MM = 2.834645669;            // pt per mm
var FS = 6, FS_SMALL = 5;

function rgb(r, g, b) { var c = new RGBColor(); c.red = r; c.green = g; c.blue = b; return c; }
var C_ATT = rgb(46, 184, 84), C_ATT_D = rgb(37, 147, 67);
var C_DIS = rgb(140, 71, 184), C_DIS_D = rgb(112, 57, 147);
var C_TEXT = rgb(0, 0, 0), C_WHITE = rgb(255, 255, 255), C_GREY = rgb(90, 90, 90);

var AB;
function X(mm) { return AB[0] + mm * MM; }
function Y(mm) { return AB[1] - mm * MM; }

function font(name) {
    try { return app.textFonts.getByName(name); } catch (e) { return null; }
}
var ARIAL = font("ArialMT"), ARIAL_B = font("Arial-BoldMT");

// text with its left / centre / right end and vertical centre at (xmm, ymm)
function label(layer, s, xmm, ymm, size, opts) {
    opts = opts || {};
    var tf = layer.textFrames.add();
    tf.contents = s;
    var ca = tf.textRange.characterAttributes;
    ca.size = size;
    if (ARIAL) ca.textFont = opts.bold ? ARIAL_B : ARIAL;
    ca.fillColor = opts.color || C_TEXT;
    var b = tf.geometricBounds;
    var w = b[2] - b[0];
    var cx = (b[0] + b[2]) / 2, cy = (b[1] + b[3]) / 2;
    var tx = X(xmm) + w / 2;
    if (opts.align === "center") tx = X(xmm);
    else if (opts.align === "right") tx = X(xmm) - w / 2;
    tf.translate(tx - cx, Y(ymm) - cy);
    return tf;
}

function dot(layer, xmm, ymm, dMm, fillCol, strokeCol, wPt) {
    var r = dMm * MM / 2;
    var e = layer.pathItems.ellipse(Y(ymm) + r, X(xmm) - r, 2 * r, 2 * r);
    e.filled = !!fillCol;
    if (fillCol) e.fillColor = fillCol;
    e.stroked = !!strokeCol;
    if (strokeCol) { e.strokeColor = strokeCol; e.strokeWidth = wPt || 0.4; }
    return e;
}

function polyline(layer, pts, col, wPt, dashes) {
    var p = layer.pathItems.add();
    var a = [];
    for (var i = 0; i < pts.length; i++) a.push([X(pts[i][0]), Y(pts[i][1])]);
    p.setEntirePath(a);
    p.filled = false; p.stroked = true;
    p.strokeColor = col; p.strokeWidth = wPt;
    p.strokeCap = StrokeCap.ROUNDENDCAP;
    if (dashes) p.strokeDashes = dashes;
    return p;
}

function placeImage(layer, file, xmm, topmm, wmm, hmm) {
    var f = new File(file);
    if (!f.exists) throw new Error("missing image " + file);
    var p = layer.placedItems.add();
    p.file = f;
    p.width = wmm * MM;
    p.height = hmm * MM;
    p.position = [X(xmm), Y(topmm)];
    p.embed();
}

// MATLAB writes ASCII hyphens; use minus signs for negative numbers and
// differences, en dashes for ranges
function fixText(doc) {
    var n = 0;
    for (var i = 0; i < doc.textFrames.length; i++) {
        var tf = doc.textFrames[i];
        var s = tf.contents, t = s;
        t = t.replace(/(\d)-(\d)/g, "$1\u2013$2");
        t = t.replace(/(^|[\s(])-(\d)/g, "$1\u2212$2");
        t = t.replace(/ - /g, " \u2212 ");
        t = t.replace(/ -$/g, " \u2212");
        if (t !== s) { tf.contents = t; n++; }
        if (ARIAL) {
            var ca = tf.textRange.characterAttributes;
            var bold = false;
            try { bold = /Bold/.test(ca.textFont.name); } catch (e) {}
            ca.textFont = bold ? ARIAL_B : ARIAL;
        }
    }
    return n;
}

var log = [];
try {
    app.userInteractionLevel = UserInteractionLevel.DONTDISPLAYALERTS;
    var mf = new File(DIR + "fig4_ai_meta.js");
    mf.open("r"); var META = eval(mf.read()); mf.close();

    var doc = app.open(new File(DIR + "fig4_ai_raw.pdf"), DocumentColorSpace.RGB);
    AB = doc.artboards[0].artboardRect;
    log.push("opened, artboard " + Math.round((AB[2] - AB[0]) / MM) + " x " + Math.round((AB[1] - AB[3]) / MM) + " mm, " +
             doc.textFrames.length + " text frames");
    log.push("text frames changed: " + fixText(doc));

    var L = doc.layers.add();
    L.name = "Stimuli and annotations";

    // ---- a: example 9-position stimulus per monkey with the RF positions ------
    var cat = function (p) { return (p >= 2 && p <= 4) ? 1 : ((p >= 6 && p <= 8) ? 2 : 0); };
    for (var m = 0; m < META.stim9.length; m++) {
        var s9 = META.stim9[m];
        placeImage(L, s9.file, s9.x, s9.top, s9.w, s9.h);
        polyline(L, s9.arc, C_WHITE, 0.6, [1.2, 1.2]);
        for (var p = 1; p <= 9; p++) {
            var q = s9.pts[p - 1], c = cat(p);
            var fill = c === 1 ? C_ATT : (c === 2 ? C_DIS : C_WHITE);
            dot(L, q[0], q[1], 1.5, fill, c === 0 ? C_TEXT : C_WHITE, 0.4);
        }
        // labels pushed outward from the arc centre
        var lab = [[1, "1"], [3, "2\u20134"], [5, "5"], [7, "6\u20138"], [9, "9"]];
        for (var k = 0; k < lab.length; k++) {
            var q2 = s9.pts[lab[k][0] - 1];
            var dx = q2[0] - s9.cue[0], dy = q2[1] - s9.cue[1], d = Math.sqrt(dx * dx + dy * dy);
            var lx = q2[0] + dx / d * 2.8, ly = q2[1] + dy / d * 2.8;
            if (lx < s9.x + 1.5 || lx > s9.x + s9.w - 1.5 || ly < s9.top + 1.5 || ly > s9.top + s9.h - 1.5) {
                lx = q2[0] - dx / d * 2.8; ly = q2[1] - dy / d * 2.8;     // would leave the image: put it inside the arc
            }
            label(L, lab[k][1], lx, ly, FS, { align: "center", color: C_WHITE, bold: true });
        }
        var yCap = s9.top + s9.h + 1.6;
        label(L, "Example stimulus, monkey " + s9.monkey, s9.x, yCap, FS);
        if (m === 0) {
            dot(L, s9.x + 0.8, yCap + 2.6, 1.3, C_ATT, C_WHITE, 0.3);
            label(L, "attended object", s9.x + 2.0, yCap + 2.6, FS_SMALL, { color: C_ATT_D });
            dot(L, s9.x + 17.3, yCap + 2.6, 1.3, C_DIS, C_WHITE, 0.3);
            label(L, "distractor object", s9.x + 18.5, yCap + 2.6, FS_SMALL, { color: C_DIS_D });
        }
    }

    // ---- c, d: example complex image -------------------------------------------
    var cp = META.comp;
    placeImage(L, cp.file, cp.x, cp.top, cp.w, cp.h);
    label(L, "Example complex image (c, d)", cp.x, cp.top + cp.h + 1.6, FS);

    // ---- save ---------------------------------------------------------------------
    var base = DIR + "fig4";
    var ai = new IllustratorSaveOptions();
    ai.compressed = true; ai.pdfCompatible = true; ai.embedLinkedFiles = true;
    doc.saveAs(new File(base + ".ai"), ai);
    var pdf = new PDFSaveOptions();
    pdf.compatibility = PDFCompatibility.ACROBAT7; pdf.preserveEditability = false;
    doc.saveAs(new File(base + ".pdf"), pdf);
    var png = new ExportOptionsPNG24();
    png.antiAliasing = true; png.transparency = false; png.artBoardClipping = true;
    png.horizontalScale = 300 / 72 * 100; png.verticalScale = 300 / 72 * 100;
    doc.exportFile(new File(base + ".png"), ExportType.PNG24, png);
    doc.close(SaveOptions.DONOTSAVECHANGES);
    log.push("saved fig4.ai, fig4.pdf, fig4.png");
} catch (err) {
    log.push("ERROR line " + err.line + ": " + err.message);
}
log.join("\n");
