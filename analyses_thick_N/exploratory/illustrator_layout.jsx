// illustrator_layout.jsx
// Opens the MATLAB-generated publication PDFs, pads each artboard so a bold
// panel letter fits in the top-left corner, and saves each figure as an
// individual .ai file. Then builds publication_figures_MASTER.ai: all six
// figures copied (as editable vectors) into one artboard, 2 columns x 3 rows
// (column 1 = activity, column 2 = latency; rows = V1, V4, IT).
//
// Run via: $ai.DoJavaScriptFile("path/to/this/file")
// or:      File > Scripts > Other Script in Illustrator
//
// Documents stay in RGB so the figure colours match the MATLAB spec exactly.

#target illustrator

// ---- Paths ------------------------------------------------------------------
var RESULTS = "C:/Users/groot2/Documents/belangrijk/2026/Capsules/results_thick/";
var SNR_STR = "0p70";
var AREAS   = ["V1", "V4", "IT"];

// ---- Layout (pt) ------------------------------------------------------------
var PAD     = 18;   // extra artboard margin (left/top) that holds the panel letter
var INSET   = 6;    // panel letter inset from artboard edge
var GAP_X   = 24;   // horizontal gap between figures in master
var GAP_Y   = 18;   // vertical gap between rows in master
var MARG    = 36;   // master document margin
var TITLE_H = 24;   // space reserved for master title

// ---- Typography -------------------------------------------------------------
var PANEL_SIZE   = 10;
var BOLD_FONT    = "Arial-BoldMT";
var REGULAR_FONT = "ArialMT";

// ---- Helpers ----------------------------------------------------------------
function safeFont(name) {
    try   { return app.textFonts.getByName(name); }
    catch (e) { return app.textFonts[0]; }
}

function blackRGB() {
    var c = new RGBColor();
    c.red = 0; c.green = 0; c.blue = 0;
    return c;
}

function styleText(tf, size, fontName) {
    var ca = tf.textRange.characterAttributes;
    ca.size      = size;
    ca.textFont  = safeFont(fontName);
    ca.fillColor = blackRGB();
}

function unlockAll(doc) {
    for (var i = 0; i < doc.layers.length; i++) {
        doc.layers[i].locked  = false;
        doc.layers[i].visible = true;
    }
    for (var j = 0; j < doc.pageItems.length; j++) {
        try { doc.pageItems[j].locked = false; } catch (e) {}
    }
}

// ---- Open one PDF, pad artboard, add panel letter ---------------------------
function openAndLabel(pdfPath, letter) {
    var f = new File(pdfPath);
    if (!f.exists) { $.writeln("NOT FOUND: " + pdfPath); return null; }

    app.preferences.PDFFileOptions.pDFCropToBox = PDFBoxType.PDFMEDIABOX;
    app.preferences.PDFFileOptions.pageToOpen   = 1;
    var doc = app.open(f);
    unlockAll(doc);

    // Grow artboard to the left/top so the letter does not collide with ticks
    var ab = doc.artboards[0];
    var r  = ab.artboardRect;               // [left, top, right, bottom]
    ab.artboardRect = [r[0] - PAD, r[1] + PAD, r[2], r[3]];
    r = ab.artboardRect;

    var tf = doc.layers[0].textFrames.add();
    tf.contents = letter;
    styleText(tf, PANEL_SIZE, BOLD_FONT);
    tf.left = r[0] + INSET;
    tf.top  = r[1] - INSET;
    tf.zOrder(ZOrderMethod.BRINGTOFRONT);
    return doc;
}

// ---- Save document as .ai --------------------------------------------------
function saveAI(doc, aiPath) {
    var opts = new IllustratorSaveOptions();
    opts.embedLinkedFiles          = true;
    opts.includeDocumentThumbnails = true;
    opts.compressed                = true;
    opts.pdfCompatible             = true;
    doc.saveAs(new File(aiPath), opts);
    $.writeln("Saved: " + aiPath);
}

// ---- Union of geometric bounds of all top-level items -----------------------
function unionBounds(doc) {
    var b = null;
    for (var li = 0; li < doc.layers.length; li++) {
        var items = doc.layers[li].pageItems;
        for (var i = 0; i < items.length; i++) {
            var g = items[i].geometricBounds;
            if (!b) { b = [g[0], g[1], g[2], g[3]]; continue; }
            b[0] = Math.min(b[0], g[0]); b[1] = Math.max(b[1], g[1]);
            b[2] = Math.max(b[2], g[2]); b[3] = Math.min(b[3], g[3]);
        }
    }
    return b;
}

// ---- Copy all artwork of src into a single group in dst --------------------
// Group everything inside src first (same-document moves are safe), then
// duplicate that one group across documents into dst's top layer.
function copyIntoGroup(src, dst) {
    var srcGrp = src.layers[0].groupItems.add();
    srcGrp.name = "__ALL__";
    for (var li = src.layers.length - 1; li >= 0; li--) {
        var items = src.layers[li].pageItems;
        // move bottom-most first to the group's top so stacking is preserved
        for (var i = items.length - 1; i >= 0; i--) {
            if (items[i].name === "__ALL__") continue;
            items[i].move(srcGrp, ElementPlacement.PLACEATBEGINNING);
        }
    }
    return srcGrp.duplicate(dst.layers[0], ElementPlacement.PLACEATEND);
}

// ---- Build figure info array -----------------------------------------------
var figures = [];
var letters = ["A", "B", "C", "D", "E", "F"];
var li = 0;
for (var ai = 0; ai < AREAS.length; ai++) {
    var area = AREAS[ai];
    figures.push({ pdf: RESULTS + "activity_along_" + area + "_snr" + SNR_STR + ".pdf",
                   ai:  RESULTS + area + "_activity_pub.ai",
                   letter: letters[li++], col: 0, row: ai });
    figures.push({ pdf: RESULTS + "propagation_latency_" + area + "_snr" + SNR_STR + ".pdf",
                   ai:  RESULTS + area + "_latency_pub.ai",
                   letter: letters[li++], col: 1, row: ai });
}

app.coordinateSystem = CoordinateSystem.DOCUMENTCOORDINATESYSTEM;
var prevUIL = app.userInteractionLevel;
app.userInteractionLevel = UserInteractionLevel.DONTDISPLAYALERTS;

var log = [];
try {
    // ---- Process each figure -------------------------------------------------
    var opened = [];
    for (var fi = 0; fi < figures.length; fi++) {
        var info = figures[fi];
        var doc  = openAndLabel(info.pdf, info.letter);
        if (!doc) { log.push("missing " + info.pdf); continue; }
        saveAI(doc, info.ai);
        var r = doc.artboards[0].artboardRect;
        info.w = r[2] - r[0];
        info.h = r[1] - r[3];
        var ub = unionBounds(doc);
        info.offL = ub[0] - r[0];   // artwork left/top relative to artboard
        info.offT = ub[1] - r[1];
        info.doc = doc;
        opened.push(info);
    }

    // ---- Master grid geometry ---------------------------------------------------
    var colW = [0, 0], rowH = [0, 0, 0];
    for (var k = 0; k < opened.length; k++) {
        colW[opened[k].col] = Math.max(colW[opened[k].col], opened[k].w);
        rowH[opened[k].row] = Math.max(rowH[opened[k].row], opened[k].h);
    }
    var masterW = MARG + colW[0] + GAP_X + colW[1] + MARG;
    var masterH = MARG + TITLE_H + rowH[0] + rowH[1] + rowH[2] + 2 * GAP_Y + MARG;

    var master = app.documents.add(DocumentColorSpace.RGB, masterW, masterH);
    master.rulerUnits = RulerUnits.Points;
    var mab = master.artboards[0].artboardRect;   // [left, top, right, bottom]

    for (var m = 0; m < opened.length; m++) {
        var o = opened[m];
        app.activeDocument = o.doc;
        var grp = copyIntoGroup(o.doc, master);

        // Align the figure's padded artboard top-left with the grid cell
        var xCell = mab[0] + MARG + (o.col === 0 ? 0 : colW[0] + GAP_X);
        var yCell = mab[1] - MARG - TITLE_H;
        for (var rr = 0; rr < o.row; rr++) yCell -= rowH[rr] + GAP_Y;

        // Keep the artwork's offset from its (padded) source artboard
        var gb = grp.geometricBounds;                 // [left, top, right, bottom]
        grp.translate((xCell + o.offL) - gb[0], (yCell + o.offT) - gb[1]);
        grp.name = o.letter + "_" + (o.col === 0 ? "activity" : "latency") + "_" + AREAS[o.row];
    }

    // ---- Title ------------------------------------------------------------------
    app.activeDocument = master;
    var titleTF = master.layers[0].textFrames.add();
    titleTF.contents = "Attentional modulation by thickness tier \u00D7 along-arm position  |  V1 \u00B7 V4 \u00B7 IT  |  monkey N";
    styleText(titleTF, 9, REGULAR_FONT);
    titleTF.left = mab[0] + MARG;
    titleTF.top  = mab[1] - MARG + 6;

    // ---- Save master, close the individual documents ------------------------------
    var masterFile = new File(RESULTS + "publication_figures_MASTER.ai");
    var ms = new IllustratorSaveOptions();
    ms.embedLinkedFiles          = true;
    ms.includeDocumentThumbnails = true;
    ms.compressed                = true;
    ms.pdfCompatible             = true;
    master.saveAs(masterFile, ms);
    log.push("Master saved: " + masterFile.fsName);

    for (var ci = 0; ci < opened.length; ci++) {
        try { opened[ci].doc.close(SaveOptions.DONOTSAVECHANGES); } catch (e) {}
    }
    app.activeDocument = master;
} catch (err) {
    log.push("ERROR line " + err.line + ": " + err.message);
} finally {
    app.userInteractionLevel = prevUIL;
}

log.join("\n");
