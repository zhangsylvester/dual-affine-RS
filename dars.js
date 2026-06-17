/* Dual Affine Robinson--Schensted correspondence -- browser/jsc port.
 *
 * A faithful JavaScript port of dual_affine_rs.py (Huang--Zhang, arXiv:2605.20383).
 * No DOM dependencies: this file only computes and returns SVG strings, so it can
 * be unit-tested under `jsc`.  Conventions and algorithm match the Python exactly.
 */
(function (root) {
  "use strict";

  // ---- partitions -------------------------------------------------------
  function trim(a) { a = a.slice(); while (a.length && a[a.length - 1] === 0) a.pop(); return a; }
  function eqArr(a, b) { a = trim(a); b = trim(b); if (a.length !== b.length) return false; for (var i = 0; i < a.length; i++) if (a[i] !== b[i]) return false; return true; }
  function isPartition(seq) { var s = trim(seq); for (var i = 0; i < s.length; i++) { if (s[i] < 0) return false; if (i + 1 < s.length && s[i] < s[i + 1]) return false; } return true; }
  function conjugate(part) { var p = trim(part); if (!p.length) return []; var out = []; for (var c = 1; c <= p[0]; c++) { var cnt = 0; for (var i = 0; i < p.length; i++) if (p[i] >= c) cnt++; out.push(cnt); } return out; }
  function partFromColumnHeights(h) { return conjugate(trim(h)); }
  function diffComposition(big, small) { var L = Math.max(big.length, small.length), o = []; for (var k = 0; k < L; k++) o.push((big[k] || 0) - (small[k] || 0)); return trim(o); }
  function sum(a) { var s = 0; for (var i = 0; i < a.length; i++) s += a[i]; return s; }

  // ---- classical RSK (row insertion) ------------------------------------
  function bisectLeft(arr, x) { var lo = 0, hi = arr.length; while (lo < hi) { var mid = (lo + hi) >> 1; if (arr[mid] < x) lo = mid + 1; else hi = mid; } return lo; }
  function rskTableau(word) {
    var rows = [];
    for (var t = 0; t < word.length; t++) {
      var cur = word[t], r = 0;
      while (true) {
        if (r === rows.length) { rows.push([cur]); break; }
        var row = rows[r], pos = bisectLeft(row, cur);
        if (pos === row.length) { row.push(cur); break; }
        var tmp = row[pos]; row[pos] = cur; cur = tmp; r++;
      }
    }
    return rows;
  }
  function rskShape(word) { return rskTableau(word).map(function (r) { return r.length; }); }

  // ---- extended affine symmetric group ----------------------------------
  function AffinePerm(window) {
    if (!(this instanceof AffinePerm)) return new AffinePerm(window);
    this.w = window.slice(); this.n = window.length; this._validate();
  }
  AffinePerm.prototype._validate = function () {
    var n = this.n;
    if (n === 0) throw new Error("empty window");
    var res = this.w.map(function (v) { return ((v % n) + n) % n; }).sort(function (a, b) { return a - b; });
    for (var i = 0; i < n; i++) if (res[i] !== i)
      throw new Error("[" + this.w.join(", ") + "] is not a valid affine window (entries must hit each residue mod " + n + " once)");
  };
  AffinePerm.prototype.call = function (j) { var n = this.n, q = Math.floor((j - 1) / n), r = (j - 1) - q * n; return this.w[r] + n * q; };
  AffinePerm.prototype.index = function () { var s = 0; for (var j = 1; j <= this.n; j++) s += this.w[j - 1] - j; return s / this.n; };
  AffinePerm.prototype.windowStr = function () { return "[" + this.w.join(", ") + "]"; };
  AffinePerm.prototype.inverse = function () {
    var n = this.n, D = 0;
    for (var k = 0; k < n; k++) D = Math.max(D, Math.abs(this.w[k] - (k + 1)));
    var spread = D + 1, inv = [];
    for (var i = 1; i <= n; i++) { var found = null; for (var j = i - spread; j <= i + spread; j++) if (this.call(j) === i) { found = j; break; } if (found === null) throw new Error("inverse search failed"); inv.push(found); }
    return new AffinePerm(inv);
  };

  // ---- lambda^m and the first stable window N0 --------------------------
  function windowWordBelow(ap, threshold) {
    var n = ap.n, word = [], k = n + 1, misses = 0;
    while (misses < n) { var v = ap.call(k); if (v <= threshold) { word.push(v); misses = 0; } else misses++; k++; }
    return word;
  }
  function lambdaM(ap, m) { return rskShape(windowWordBelow(ap, ap.n * (m - 1))); }
  function firstFullWindow(ap) { var Wmax = Math.max.apply(null, ap.w); return Math.ceil(Wmax / ap.n) + 1; }
  function findFirstStableWindow(ap, search) {
    var n = ap.n, Nfull = firstFullWindow(ap);
    if (search == null) search = 6 * n + 40;
    var lam = {};
    for (var m = Nfull; m <= Nfull + search + 2; m++) lam[m] = lambdaM(ap, m);
    for (var mm = Nfull; mm < Nfull + search; mm++) {
      var mu1 = diffComposition(lam[mm + 1], lam[mm]);
      var mu2 = diffComposition(lam[mm + 2], lam[mm + 1]);
      if (isPartition(mu1) && eqArr(mu1, mu2)) return { N0: mm, lam: trim(lam[mm]), mu: trim(mu1) };
    }
    throw new Error("no stable window found within search range");
  }

  // ---- the affine growth diagram with colored shadow lines --------------
  function UF() { this.p = {}; }
  UF.prototype.find = function (x) { if (!(x in this.p)) this.p[x] = x; var root = x; while (this.p[root] !== root) root = this.p[root]; while (this.p[x] !== root) { var nx = this.p[x]; this.p[x] = root; x = nx; } return root; };
  UF.prototype.union = function (a, b) { var ra = this.find(a), rb = this.find(b); if (ra !== rb) this.p[ra] = rb; };

  function GrowthDiagram(ap, N0) { this.ap = ap; this.N0 = N0; this.H = {}; this.V = {}; }
  function key(i, j) { return i + "," + j; }

  GrowthDiagram.build = function (ap, N0) {
    var n = ap.n, D = new GrowthDiagram(ap, N0);
    var Wmin = Math.min.apply(null, ap.w);
    D.i_top = Wmin - 1;
    D.i_bot = N0 * n + n;
    var j_right = (N0 + 2) * n;
    while (true) { var tmin = Infinity; for (var b = j_right; b < j_right + n; b++) tmin = Math.min(tmin, ap.call(b)); if (tmin > D.i_bot) break; j_right += n; }
    D.j_right = j_right;
    D._fill(); D._components(); D._color();
    return D;
  };

  GrowthDiagram.prototype._fill = function () {
    var ap = this.ap, n = ap.n, H = this.H, V = this.V;
    var i_top = this.i_top, i_bot = this.i_bot, j_right = this.j_right;
    for (var j = 1; j <= j_right; j++) H[key(i_top - 1, j)] = 0;
    for (var i = i_top; i <= i_bot; i++) V[key(i, j_right)] = 0;
    for (i = i_top; i <= i_bot; i++) {
      for (j = j_right; j >= 1; j--) {
        var north = H[key(i - 1, j)], east = V[key(i, j)];
        var marked = (ap.call(j) === i), south, west;
        if (marked) { if (north !== 0 || east !== 0) throw new Error("marked tile (" + i + "," + j + ") N=" + north + " E=" + east); south = 1; west = 1; }
        else if (north !== east) { south = north; west = east; }
        else { var a = north; if (a === 0) { south = 0; west = 0; } else { south = a + 1; west = a + 1; } }
        H[key(i, j)] = south; V[key(i, j - 1)] = west;
      }
    }
  };

  GrowthDiagram.prototype._tileEdges = function (i, j) {
    return { north: "H," + (i - 1) + "," + j, south: "H," + i + "," + j, west: "V," + i + "," + (j - 1), east: "V," + i + "," + j };
  };
  GrowthDiagram.prototype.labelOfEdge = function (e) { var p = e.split(","), kind = p[0], r = +p[1], c = +p[2]; return kind === "H" ? this.H[key(r, c)] : this.V[key(r, c)]; };

  GrowthDiagram.prototype._components = function () {
    var ap = this.ap, H = this.H, V = this.V, uf = new UF();
    this.uf = uf;
    var i, j;
    for (i = this.i_top; i <= this.i_bot; i++) for (j = 1; j <= this.j_right; j++) {
      var ed = this._tileEdges(i, j);
      var nL = H[key(i - 1, j)], eL = V[key(i, j)], sL = H[key(i, j)], wL = V[key(i, j - 1)];
      var marked = (ap.call(j) === i);
      if (nL === 0 && eL === 0 && sL === 0 && wL === 0) continue;
      if (marked) uf.union(ed.south, ed.west);
      else if (nL === eL) { uf.union(ed.north, ed.east); uf.union(ed.south, ed.west); }
      else { if (nL !== 0) uf.union(ed.north, ed.south); if (eL !== 0) uf.union(ed.east, ed.west); }
    }
    // members & component labels
    this.members = {}; this.compLabel = {};
    var self = this;
    function lab(e) { return self.labelOfEdge(e); }
    for (var e in uf.p) { var rt = uf.find(e); (this.members[rt] || (this.members[rt] = [])).push(e); this.compLabel[rt] = lab(e); }
    // crossing pairs (two shadow lines that actually cross, at a cross tile)
    var crossing = {};
    for (i = this.i_top; i <= this.i_bot; i++) for (j = 1; j <= this.j_right; j++) {
      var nL2 = H[key(i - 1, j)], eL2 = V[key(i, j)];
      var marked2 = (ap.call(j) === i);
      if (!marked2 && nL2 !== eL2 && nL2 !== 0 && eL2 !== 0) {
        var e2 = this._tileEdges(i, j);
        var vroot = uf.find(e2.north), hroot = uf.find(e2.east);
        crossing[[vroot, hroot].sort().join("|")] = true;
      }
    }
    // repelling parents at bump tiles (only for non-crossing pairs)
    this.repelParent = {};
    for (i = this.i_top; i <= this.i_bot; i++) for (j = 1; j <= this.j_right; j++) {
      var nL3 = H[key(i - 1, j)], eL3 = V[key(i, j)];
      var marked3 = (ap.call(j) === i);
      if (!marked3 && nL3 === eL3 && nL3 !== 0) {
        var e3 = this._tileEdges(i, j);
        var ne = uf.find(e3.north), sw = uf.find(e3.south);
        if (crossing[[ne, sw].sort().join("|")]) continue;
        if (sw in this.repelParent && this.repelParent[sw] !== ne) throw new Error("non-unique repeller");
        this.repelParent[sw] = ne;
      }
    }
  };

  GrowthDiagram.prototype._color = function () {
    var uf = this.uf, crossings = [], seen = {};
    for (var i = this.i_top; i <= this.i_bot; i++) {
      if (this.V[key(i, 0)] === 1) {
        var root = uf.find("V," + i + ",0");
        if (this.compLabel[root] === 1 && !(root in seen)) { seen[root] = true; crossings.push([i, root]); }
      }
    }
    crossings.sort(function (a, b) { return a[0] - b[0]; });
    this.N = crossings.length;
    this.colorOfRoot_ = {};
    for (var c = 0; c < crossings.length; c++) this.colorOfRoot_[crossings[c][1]] = c + 1;
  };

  GrowthDiagram.prototype.colorOfRoot = function (root) {
    if (root in this.colorOfRoot_) return this.colorOfRoot_[root];
    var chain = [root], cur = root;
    while (this.compLabel[cur] !== 1) {
      if (!(cur in this.repelParent)) throw new Error("no repelling parent for label " + this.compLabel[cur]);
      cur = this.repelParent[cur]; chain.push(cur);
    }
    var col = this.colorOfRoot_[cur];
    for (var k = 0; k < chain.length; k++) this.colorOfRoot_[chain[k]] = col;
    return col;
  };
  GrowthDiagram.prototype.colorOfEdge = function (e) { return this.colorOfRoot(this.uf.find(e)); };
  GrowthDiagram.prototype.lineIdOfEdge = function (e) { return this.uf.find(e); };

  GrowthDiagram.prototype.eastEdges = function (m) { var n = this.ap.n, out = []; for (var t = 1; t <= n; t++) out.push("V," + ((m - 1) * n + t) + "," + n); return out; };
  GrowthDiagram.prototype.northEdges = function (m) { var n = this.ap.n, out = []; for (var t = 1; t <= n; t++) out.push("H," + ((m - 1) * n) + "," + (n - t + 1)); return out; };
  GrowthDiagram.prototype.lambdaAt = function (m) {
    var n = this.ap.n, top = (m - 1) * n, heights = {};
    for (var t = this.i_top; t <= top; t++) { var c = this.V[key(t, n)] || 0; if (c > 0) heights[c] = (heights[c] || 0) + 1; }
    var ks = Object.keys(heights).map(Number); if (!ks.length) return [];
    var maxc = Math.max.apply(null, ks), arr = []; for (var cc = 1; cc <= maxc; cc++) arr.push(heights[cc] || 0);
    return partFromColumnHeights(arr);
  };

  // ---- forward map ------------------------------------------------------
  function dualAffineRS(ap) {
    var n = ap.n, fs = findFirstStableWindow(ap), N0 = fs.N0, lam = fs.lam, mu = fs.mu;
    var D = GrowthDiagram.build(ap, N0);
    var lamDiag = D.lambdaAt(N0);
    if (!eqArr(lamDiag, lam)) throw new Error("lambda mismatch diagram " + lamDiag + " vs " + lam);
    var eastRows = {}, northRows = {}, t, e, r;
    var ee = D.eastEdges(N0), ne = D.northEdges(N0);
    for (t = 0; t < n; t++) { r = D.colorOfEdge(ee[t]); (eastRows[r] || (eastRows[r] = [])).push(t + 1); }
    for (t = 0; t < n; t++) { r = D.colorOfEdge(ne[t]); (northRows[r] || (northRows[r] = [])).push(t + 1); }
    function tab(rows) { var mx = 0; for (var k in rows) mx = Math.max(mx, +k); var out = []; for (var i = 1; i <= mx; i++) out.push((rows[i] || []).slice().sort(function (a, b) { return a - b; })); return out; }
    var Pbar = tab(eastRows), Qbar = tab(northRows);
    var shapeP = Pbar.map(function (x) { return x.length; }), shapeQ = Qbar.map(function (x) { return x.length; });
    if (!eqArr(shapeP, shapeQ)) throw new Error("Pbar/Qbar shape mismatch");
    if (!eqArr(shapeP, mu)) throw new Error("shape != mu");
    if (sum(lam) !== n * (N0 - 2) - ap.index()) throw new Error("index relation failed");
    return { Pbar: Pbar, Qbar: Qbar, lam: lam, N0: N0, mu: mu, diagram: D, index: ap.index() };
  }

  // ---- lambda-looparrow + reverse map -----------------------------------
  function looparrow(lam, tabRows) {
    var mu = tabRows.map(function (x) { return x.length; });
    var L = Math.max(lam.length, mu.length), l = lam.slice(), m = mu.slice();
    while (l.length < L) l.push(0); while (m.length < L) m.push(0);
    var cells = {}; // "r,c" -> value, 0-based
    for (var r = 0; r < L; r++) { var content = (tabRows[r] || []).slice().sort(function (a, b) { return a - b; }); for (var k = 0; k < content.length; k++) cells[r + "," + (l[r] + k)] = content[k]; }
    return { cells: cells, colOf: function (v) { for (var rc in cells) if (cells[rc] === v) return (+rc.split(",")[1]) + 1; throw new Error("missing " + v); } };
  }

  function dualAffineRSInverse(Pbar, Qbar, lam, N0, n) {
    var shapeP = Pbar.map(function (x) { return x.length; });
    if (!eqArr(shapeP, Qbar.map(function (x) { return x.length; }))) throw new Error("shapes differ");
    if (sum(shapeP) !== n) throw new Error("shape not a partition of n");
    var P = looparrow(lam, Pbar), Q = looparrow(lam, Qbar);
    var colP = [], colQ = [];
    for (var i = 1; i <= n; i++) { colP.push(P.colOf(i)); colQ.push(Q.colOf(i)); }
    var H = {}, V = {}, base = (N0 - 1) * n;
    for (var t = 1; t <= n; t++) H[key(base, n - t + 1)] = colQ[t - 1];
    for (t = 1; t <= n; t++) V[key(base + t, n)] = colP[t - 1];
    var marks = {}, m = N0 - 1, guard = 0;
    while (true) {
      var top = (m - 1) * n, bottom = m * n, ii, jj;
      for (ii = top + 1; ii <= bottom; ii++) V[key(ii, 0)] = V[key(ii + n, n)] || 0;
      var anyNonzero = false;
      for (ii = bottom; ii > top; ii--) for (jj = 1; jj <= n; jj++) {
        var south = H[key(ii, jj)] || 0, west = V[key(ii, jj - 1)] || 0, north, east;
        if (south !== west) { north = south; east = west; }
        else if (south === 0) { north = 0; east = 0; }
        else if (south === 1) { north = 0; east = 0; marks[jj] = ii; }
        else { north = south - 1; east = south - 1; }
        H[key(ii - 1, jj)] = north; V[key(ii, jj)] = east;
        if (north || east || south || west) anyNonzero = true;
      }
      if (!anyNonzero && Object.keys(marks).length >= n) break;
      m--; guard++;
      if (guard > 4 * n + 200) throw new Error("reverse did not terminate");
    }
    var win = [];
    for (var j = 1; j <= n; j++) { if (!(j in marks)) throw new Error("no mark in column " + j); win.push(marks[j]); }
    return new AffinePerm(win);
  }

  // ---- SVG rendering (returns a string; mirrors render.py) ---------------
  var PALETTE = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#117733", "#882255", "#999999", "#440154"];
  function colorHex(c) { return PALETTE[(c - 1) % PALETTE.length]; }

  function svgDiagram(ap, opts) {
    opts = opts || {};
    var scale = opts.scale || 22, showLabels = opts.showLabels !== false, showEdges = !!opts.showEdges;
    var res = dualAffineRS(ap), D = res.diagram, N0 = res.N0, n = ap.n;
    var imin = D.i_top, imax = (N0 + 1) * n, jmax = 1;
    for (var i = imin; i <= imax; i++) for (var j = 0; j <= D.j_right; j++) if ((D.V[key(i, j)] || 0) || (D.H[key(i, j)] || 0)) jmax = Math.max(jmax, j);
    var jmin = 0; jmax = jmax + 1;
    var padLeft = 4, pad = 1.2;
    var W = (jmax - jmin + padLeft + pad) * scale, Hh = (imax - imin + 2 * pad) * scale;
    function X(j) { return (j - jmin + padLeft) * scale; }
    function Y(i) { return (i - imin + pad) * scale; }
    var out = [];
    out.push('<svg xmlns="http://www.w3.org/2000/svg" width="' + W.toFixed(0) + '" height="' + Hh.toFixed(0) + '" viewBox="0 0 ' + W.toFixed(0) + ' ' + Hh.toFixed(0) + '" font-family="ui-monospace,Menlo,monospace">');
    out.push('<rect width="' + W.toFixed(0) + '" height="' + Hh.toFixed(0) + '" fill="var(--bg,#fff)"/>');
    for (j = jmin; j <= jmax; j++) out.push('<line x1="' + X(j).toFixed(1) + '" y1="' + Y(imin).toFixed(1) + '" x2="' + X(j).toFixed(1) + '" y2="' + Y(imax).toFixed(1) + '" stroke="#e8e8e8"/>');
    for (i = imin; i <= imax; i++) out.push('<line x1="' + X(jmin).toFixed(1) + '" y1="' + Y(i).toFixed(1) + '" x2="' + X(jmax).toFixed(1) + '" y2="' + Y(i).toFixed(1) + '" stroke="#e8e8e8"/>');
    // windows
    var mlo = Math.floor(imin / n), mhi = N0 + 1;
    for (var m = mlo; m <= mhi; m++) {
      var top = (m - 1) * n, bot = m * n; if (bot <= imin || top >= imax) continue;
      var stable = (m === N0), col = stable ? "#111" : "#9aa0a6", swd = stable ? 2 : 1;
      var yT = Y(Math.max(top, imin)), yB = Y(Math.min(bot, imax));
      out.push('<rect x="' + X(0).toFixed(1) + '" y="' + yT.toFixed(1) + '" width="' + (X(n) - X(0)).toFixed(1) + '" height="' + (yB - yT).toFixed(1) + '" fill="none" stroke="' + col + '" stroke-width="' + swd + '"/>');
      if (top >= imin && top + n <= imax + 1)
        out.push('<text x="' + (X(0) - 6).toFixed(1) + '" y="' + (Y((top + bot) / 2) + 4).toFixed(1) + '" text-anchor="end" font-size="' + (0.62 * scale).toFixed(0) + '" fill="' + col + '">Ω' + sub(m) + (stable ? "★" : "") + '</text>');
    }
    var r = 0.5, swl = 2.2;
    function seg(x1, y1, x2, y2, c, lid) { out.push('<line class="sl" data-line="' + lid + '" x1="' + x1.toFixed(2) + '" y1="' + y1.toFixed(2) + '" x2="' + x2.toFixed(2) + '" y2="' + y2.toFixed(2) + '" stroke="' + colorHex(c) + '" stroke-width="' + swl + '" stroke-linecap="round"/>'); }
    function arc(x1, y1, x2, y2, cx, cy, c, lid) { var sweep = ((x2 - x1) * (cy - y1) - (y2 - y1) * (cx - x1)) < 0 ? 1 : 0; out.push('<path class="sl" data-line="' + lid + '" d="M ' + x1.toFixed(2) + ' ' + y1.toFixed(2) + ' A ' + (r * scale).toFixed(2) + ' ' + (r * scale).toFixed(2) + ' 0 0 ' + sweep + ' ' + x2.toFixed(2) + ' ' + y2.toFixed(2) + '" fill="none" stroke="' + colorHex(c) + '" stroke-width="' + swl + '" stroke-linecap="round"/>'); }
    for (i = imin + 1; i <= imax; i++) for (j = 1; j <= jmax; j++) {
      var nL = D.H[key(i - 1, j)] || 0, sL = D.H[key(i, j)] || 0, wL = D.V[key(i, j - 1)] || 0, eL = D.V[key(i, j)] || 0;
      var marked = (ap.call(j) === i);
      if (!(nL || sL || wL || eL) && !marked) continue;
      var nmx = X(j - 0.5), nmy = Y(i - 1), smx = X(j - 0.5), smy = Y(i), wmx = X(j - 1), wmy = Y(i - 0.5), emx = X(j), emy = Y(i - 0.5), cx = X(j - 0.5), cy = Y(i - 0.5);
      if (marked) {
        var lid0 = D.lineIdOfEdge("H," + i + "," + j);
        arc(wmx, wmy, smx, smy, cx, cy, D.colorOfEdge("H," + i + "," + j), lid0);
        out.push('<circle cx="' + cx.toFixed(2) + '" cy="' + cy.toFixed(2) + '" r="' + (0.13 * scale).toFixed(2) + '" fill="var(--ink,#111)"/>');
      } else if (nL === eL && nL !== 0) {
        arc(nmx, nmy, emx, emy, cx, cy, D.colorOfEdge("H," + (i - 1) + "," + j), D.lineIdOfEdge("H," + (i - 1) + "," + j));
        arc(wmx, wmy, smx, smy, cx, cy, D.colorOfEdge("H," + i + "," + j), D.lineIdOfEdge("H," + i + "," + j));
      } else if (nL !== eL) {
        if (nL) seg(nmx, nmy, smx, smy, D.colorOfEdge("H," + i + "," + j), D.lineIdOfEdge("H," + i + "," + j));
        if (eL) seg(wmx, wmy, emx, emy, D.colorOfEdge("V," + i + "," + j), D.lineIdOfEdge("V," + i + "," + j));
      }
      if (showEdges) {
        if (sL) out.push('<text x="' + smx.toFixed(1) + '" y="' + (smy - 1).toFixed(1) + '" text-anchor="middle" font-size="' + (0.32 * scale).toFixed(0) + '" fill="#888">' + sL + '</text>');
      }
    }
    if (showLabels) {
      for (i = imin + 1; i <= imax; i++) { var lab = D.V[key(i, 0)] || 0; if (lab) out.push('<text x="' + (X(0) - 22).toFixed(1) + '" y="' + (Y(i - 0.5) + 4).toFixed(1) + '" text-anchor="end" font-size="' + (0.42 * scale).toFixed(0) + '" fill="' + colorHex(D.colorOfEdge("V," + i + ",0")) + '">' + lab + '</text>'); }
    }
    out.push('</svg>');
    // per-shadow-line info (constant label + colour) keyed by line id
    var lineInfo = {};
    for (var rootk in D.members) { try { lineInfo[rootk] = { label: D.compLabel[rootk], color: D.colorOfRoot(rootk) }; } catch (e) { } }
    return { svg: out.join("\n"), res: res, region: { imin: imin, imax: imax, jmax: jmax }, lineInfo: lineInfo };
  }
  var SUB = "₀₁₂₃₄₅₆₇₈₉";
  function sub(k) { return String(k).split("").map(function (d) { return d === "-" ? "₋" : SUB[+d]; }).join(""); }

  function partStr(p) { p = trim(p); return p.length ? "(" + p.join(", ") + ")" : "∅"; }

  root.DARS = {
    AffinePerm: AffinePerm, dualAffineRS: dualAffineRS, dualAffineRSInverse: dualAffineRSInverse,
    findFirstStableWindow: findFirstStableWindow, firstFullWindow: firstFullWindow, lambdaM: lambdaM,
    GrowthDiagram: GrowthDiagram, svgDiagram: svgDiagram, partStr: partStr, colorHex: colorHex,
    PALETTE: PALETTE, sub: sub, trim: trim, diffComposition: diffComposition, isPartition: isPartition, eqArr: eqArr
  };
})(typeof globalThis !== "undefined" ? globalThis : this);
