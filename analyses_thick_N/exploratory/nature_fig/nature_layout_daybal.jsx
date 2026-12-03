// nature_layout_daybal.jsx  (copy of nature_layout.jsx for the _daybal outputs:
// all families, day-balanced responses, within-site latencies; new panels d-f;
// the original figures are not touched)
// Finishes Figure 1 in Illustrator:
//   * for each monkey folder (results_thick/ = N, results_thick_F/ = F) that has
//     nature_fig1_raw.pdf (exact 183 mm page from MATLAB):
//   * draws panel a (task schematic) as editable vector art in the space
//     MATLAB left free
//   * adds Nature-style panel letters (8 pt bold, lowercase)
//   * saves nature_fig1.ai and exports nature_fig1.pdf + a 300 dpi PNG preview
// The Extended Data figures get panel letters and .ai/.pdf exports too.
//
// Run via: $ai.DoJavaScriptFile("path/to/this/file")  (returns a log string)

#target illustrator

var ROOT = "C:/Users/groot2/Documents/belangrijk/2026/Capsules/";
var FOLDERS = ["results_thick/", "results_thick_F/"];
// Stimulus geometry per monkey comes from nature_fig_meta.js (make_nature_figure.m);
// these monkey N values are only a fallback.
var META_DEFAULT = { monkey: "N", pxPerDeg: 44.82, armLenDeg: 7.5, armAngleDeg: 44,
                     wPx: [20, 40, 60], rng: ["0.4\u20130.5\u00B0", "0.7\u20131.1\u00B0", "1.1\u20131.6\u00B0"] };
var MM = 2.834645669;            // pt per mm

// ---- Colours (RGB, match MATLAB) ------------------------------------------------
function rgb(r, g, b) { var c = new RGBColor(); c.red = r; c.green = g; c.blue = b; return c; }
var C_ATT   = rgb(46, 184, 84);
var C_DIS   = rgb(140, 71, 184);
var C_CUE   = rgb(255, 214, 0);
var C_TIER  = [rgb(184, 184, 184), rgb(102, 102, 102), rgb(13, 13, 13)];
var C_TEXT  = rgb(0, 0, 0);
var C_GREY  = rgb(102, 102, 102);
var C_RF    = rgb(38, 38, 38);
var C_ARROW = rgb(230, 85, 13);

// ---- Geometry helpers (mm from the artboard's top-left) ---------------------------
var AB;   // artboard rect [left, top, right, bottom] of the active document
function X(mm) { return AB[0] + mm * MM; }
function Y(mm) { return AB[1] - mm * MM; }

function font(name) {
    try { return app.textFonts.getByName(name); } catch (e) { return app.textFonts[0]; }
}
var ARIAL = font("ArialMT"), ARIAL_B = font("Arial-BoldMT");

function label(layer, s, xmm, ymm, size, opts) {
    opts = opts || {};
    var tf = layer.textFrames.add();
    tf.contents = s;
    var ca = tf.textRange.characterAttributes;
    ca.size = size;
    ca.textFont = opts.bold ? ARIAL_B : ARIAL;
    ca.fillColor = opts.color || C_TEXT;
    // keep left justification; alignment is applied below from the measured bounds
    tf.textRange.paragraphAttributes.justification = Justification.LEFT;
    // (xmm, ymm) is the left / centre / right end of the text, vertically centred.
    // Measure the real bounds and move the text's centre onto the target point.
    var b  = tf.geometricBounds;          // [l, t, r, b]
    var w  = b[2] - b[0];
    var cx = (b[0] + b[2]) / 2, cy = (b[1] + b[3]) / 2;
    // (no nested ?: here - ExtendScript groups it left-to-right)
    var tx = X(xmm) + w / 2;
    if (opts.align === "center")     tx = X(xmm);
    else if (opts.align === "right") tx = X(xmm) - w / 2;
    tf.translate(tx - cx, Y(ymm) - cy);
    if (opts.rotate) tf.rotate(opts.rotate);   // about its centre
    return tf;
}

function capsule(layer, x1, y1, x2, y2, widthMm, col) {
    var p = layer.pathItems.add();
    p.setEntirePath([[X(x1), Y(y1)], [X(x2), Y(y2)]]);
    p.filled = false;
    p.stroked = true;
    p.strokeColor = col;
    p.strokeWidth = widthMm * MM;
    p.strokeCap = StrokeCap.ROUNDENDCAP;
    return p;
}

function line(layer, pts, col, wPt, dashed) {
    var p = layer.pathItems.add();
    var a = [];
    for (var i = 0; i < pts.length; i++) a.push([X(pts[i][0]), Y(pts[i][1])]);
    p.setEntirePath(a);
    p.filled = false; p.stroked = true;
    p.strokeColor = col; p.strokeWidth = wPt;
    p.strokeCap = StrokeCap.BUTTENDCAP;
    if (dashed) p.strokeDashes = [2, 1.5];
    return p;
}

function dot(layer, xmm, ymm, dMm, fillCol, strokeCol) {
    var r = dMm * MM / 2;
    var e = layer.pathItems.ellipse(Y(ymm) + r, X(xmm) - r, 2 * r, 2 * r);
    e.filled = true; e.fillColor = fillCol;
    e.stroked = !!strokeCol;
    if (strokeCol) { e.strokeColor = strokeCol; e.strokeWidth = 0.4; }
    return e;
}

function square(layer, cxmm, cymm, sMm, angleDeg) {
    var s = sMm * MM;
    var r = layer.pathItems.rectangle(Y(cymm) + s / 2, X(cxmm) - s / 2, s, s);
    r.filled = false;                     // outline only, the arm shows through
    r.stroked = true; r.strokeColor = C_RF; r.strokeWidth = 0.6;
    if (angleDeg) r.rotate(angleDeg);
    return r;
}

function arrow(layer, x1, y1, x2, y2, col, wPt) {
    line(layer, [[x1, y1], [x2, y2]], col, wPt, false);
    // head
    var ang = Math.atan2(y2 - y1, x2 - x1), L = 1.6, Wd = 0.8;
    var bx = x2 - L * Math.cos(ang), by = y2 - L * Math.sin(ang);
    var nx = -Math.sin(ang) * Wd, ny = Math.cos(ang) * Wd;
    var h = layer.pathItems.add();
    h.setEntirePath([[X(x2), Y(y2)], [X(bx + nx), Y(by + ny)], [X(bx - nx), Y(by - ny)]]);
    h.closed = true; h.filled = true; h.fillColor = col; h.stroked = false;
}

function panelLetter(layer, ch, xmm, ymm) {
    var tf = layer.textFrames.add();
    tf.contents = ch;
    var ca = tf.textRange.characterAttributes;
    ca.size = 8; ca.textFont = ARIAL_B; ca.fillColor = C_TEXT;
    tf.position = [X(xmm), Y(ymm)];      // top-left of the frame
    tf.name = "panel_" + ch;
    return tf;
}

// ---- Panel a: task schematic --------------------------------------------------------
// Stimulus geometry (median arm length, angle between arms, tier widths) from
// ALLCOORDS / ALLTAB of the monkey, passed in as meta.
// Three stimuli, one per width tier (true widths, same scale); the top one
// carries the task annotations, the right column is the grey key for c-e.
function drawSchematic(doc, meta) {
    var L = doc.layers.add();
    L.name = "a_schematic";
    var DEG = 3.6;                        // mm per degree in the drawing
    var PXDEG = meta.pxPerDeg;
    var armLen = meta.armLenDeg * DEG;    // mm
    var halfDeg = meta.armAngleDeg / 2;
    var a = halfDeg * Math.PI / 180;      // half-angle between arms
    var ca = Math.cos(a), sa = Math.sin(a);
    var uT = [ca, sa],  nT = [-sa, ca];   // attended arm runs down-right; nT = its outer side
    var uD = [ca, -sa], nD = [-sa, -ca];  // distractor arm runs up-right; nD = its outer side
    var jx = 10;
    var rowY  = [18, 47, 76];             // junction y per row (mm from top)
    var wPx   = meta.wPx;                 // mid-range width per tier (px)
    var names = ["Thin", "Medium", "Thick"];
    var rng   = meta.rng;
    var dotD  = 1.2;

    for (var r = 0; r < 3; r++) {
        var jy = rowY[r];
        var onArm = (function (jy0) {
            return function (u, n, along, off) {
                return [jx + along * u[0] + off * n[0], jy0 + along * u[1] + off * n[1]];
            };
        })(jy);
        var wmm  = wPx[r] / PXDEG * DEG;
        var tipT = onArm(uT, nT, armLen, 0), tipD = onArm(uD, nD, armLen, 0);

        capsule(L, jx, jy, tipD[0], tipD[1], wmm, C_DIS);
        capsule(L, jx, jy, tipT[0], tipT[1], wmm, C_ATT);
        dot(L, jx, jy, dotD, C_CUE, rgb(90, 90, 90));
        dot(L, tipT[0], tipT[1], dotD, C_CUE, rgb(90, 90, 90));
        dot(L, tipD[0], tipD[1], dotD, C_CUE, rgb(90, 90, 90));

        // width key: grey swatch at the true width + name and range
        var kx = 41;
        capsule(L, kx + wmm / 2, jy, kx + 7 - wmm / 2, jy, wmm, C_TIER[r]);
        label(L, names[r], kx + 9.5, jy - 1.6, 6, {});
        label(L, rng[r],   kx + 9.5, jy + 1.8, 6, { color: C_GREY });

        if (r === 0) {
            // task annotations on the thin stimulus
            label(L, "Cue", jx - 3.2, jy, 6, { align: "right" });
            label(L, "Target", tipT[0] + 2.0, tipT[1] + 0.3, 6, { align: "left" });
            var pA = onArm(uT, nT, 0.90 * armLen, 3.0), pD = onArm(uD, nD, 0.80 * armLen, 3.0);
            label(L, "Attended",   pA[0], pA[1], 5.5, { color: rgb(30, 140, 60),  align: "center", rotate: -halfDeg });
            label(L, "Distractor", pD[0], pD[1], 5.5, { color: rgb(110, 50, 150), align: "center", rotate: halfDeg });

            var d = 4.1 * DEG, rf = 0.9 * DEG;
            var rT = onArm(uT, nT, d, 0), rD = onArm(uD, nD, d, 0);
            square(L, rT[0], rT[1], rf, 0);
            square(L, rD[0], rD[1], rf, 0);
            label(L, "RF", rT[0] + 2.8, rT[1] - 2.6, 5.5, { align: "left", color: C_RF });
            label(L, "RF", rD[0] + 2.8, rD[1] + 2.6, 5.5, { align: "left", color: C_RF });

            var o = 3.0;
            var a0 = onArm(uT, nT, 1.0, o), a1 = onArm(uT, nT, d - 1.0, o);
            arrow(L, a0[0], a0[1], a1[0], a1[1], C_ARROW, 0.7);
            var pm = onArm(uT, nT, (d - 1.0) / 2 + 0.5, o + 2.3);
            label(L, "Distance from junction", pm[0], pm[1], 5, { color: C_ARROW, align: "center", rotate: -halfDeg });
        }
    }
    label(L, "Object width", 41, 4.2, 6, { bold: true });

    // scale bar (2 deg), bottom left under the thick stimulus
    line(L, [[2.5, 88], [2.5 + 2 * DEG, 88]], rgb(0, 0, 0), 0.8, false);
    label(L, "2\u00B0", 2.5 + DEG, 90.2, 6, { align: "center" });
    return L;
}

// ---- Utilities ----------------------------------------------------------------------
function openPDF(path) {
    app.preferences.PDFFileOptions.pDFCropToBox = PDFBoxType.PDFMEDIABOX;
    app.preferences.PDFFileOptions.pageToOpen = 1;
    var doc = app.open(new File(path));
    AB = doc.artboards[0].artboardRect;
    return doc;
}

function saveAll(doc, base) {
    var ai = new IllustratorSaveOptions();
    ai.compressed = true; ai.pdfCompatible = true; ai.embedLinkedFiles = true;
    doc.saveAs(new File(base + ".ai"), ai);

    var pdf = new PDFSaveOptions();
    pdf.compatibility = PDFCompatibility.ACROBAT7;
    pdf.preserveEditability = false;
    pdf.generateThumbnails = true;
    doc.saveAs(new File(base + ".pdf"), pdf);

    var png = new ExportOptionsPNG24();
    png.antiAliasing = true; png.transparency = false; png.artBoardClipping = true;
    png.horizontalScale = 300 / 72 * 100; png.verticalScale = 300 / 72 * 100;
    doc.exportFile(new File(base + "_preview.png"), ExportType.PNG24, png);

    // re-open the .ai so the editable document stays in front
    doc.close(SaveOptions.DONOTSAVECHANGES);
    return app.open(new File(base + ".ai"));
}

// ---- Main ---------------------------------------------------------------------------
app.coordinateSystem = CoordinateSystem.DOCUMENTCOORDINATESYSTEM;
var prevUIL = app.userInteractionLevel;
app.userInteractionLevel = UserInteractionLevel.DONTDISPLAYALERTS;
var log = [];
var lastFig = null;
try {
    for (var fi = 0; fi < FOLDERS.length; fi++) {
        var RESULTS = ROOT + FOLDERS[fi];
        if (!new File(RESULTS + "nature_fig1_raw_daybal.pdf").exists) continue;
        var meta = META_DEFAULT;
        var mf = new File(RESULTS + "nature_fig_meta_daybal.js");
        if (mf.exists) { mf.open("r"); meta = eval(mf.read()); mf.close(); }

        // Figure 1
        var doc = openPDF(RESULTS + "nature_fig1_raw_daybal.pdf");
        drawSchematic(doc, meta);
        var LL = doc.layers.add(); LL.name = "panel_letters";
        panelLetter(LL, "a", 1.5, 1.5);
        panelLetter(LL, "b", 63, 1.5);
        panelLetter(LL, "c", 63, 47.5);
        panelLetter(LL, "d", 1.5, 94.5);
        panelLetter(LL, "e", 57, 94.5);
        panelLetter(LL, "f", 120, 94.5);
        lastFig = saveAll(doc, RESULTS + "nature_fig1_daybal");
        log.push("[" + meta.monkey + "] Fig1 saved");

        // Extended Data 1 and 2: letters only
        var ed = [["nature_ED1_daybal", [["a", 1.5, 1.5], ["b", 1.5, 40.5]]],
                  ["nature_ED2_daybal", [["a", 1.5, 2.0], ["b", 1.5, 43.0], ["c", 1.5, 84.0]]]];
        for (var k = 0; k < ed.length; k++) {
            var d2 = openPDF(RESULTS + ed[k][0] + ".pdf");
            var L2 = d2.layers.add(); L2.name = "panel_letters";
            for (var j = 0; j < ed[k][1].length; j++) {
                panelLetter(L2, ed[k][1][j][0], ed[k][1][j][1], ed[k][1][j][2]);
            }
            var d2b = saveAll(d2, RESULTS + ed[k][0] + "_final");
            d2b.close(SaveOptions.DONOTSAVECHANGES);
            log.push("[" + meta.monkey + "] " + ed[k][0] + " saved");
        }
    }
    if (lastFig) app.activeDocument = lastFig;
} catch (err) {
    log.push("ERROR line " + err.line + ": " + err.message);
} finally {
    app.userInteractionLevel = prevUIL;
}
log.join("\n");
