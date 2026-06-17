#!/usr/bin/env python3
"""Assemble the self-contained interactive applet.html by inlining dars.js.

Run:  python3 build_applet.py   ->   writes applet.html
This keeps dars.js as the single source of truth for the algorithm.
"""
import pathlib

HERE = pathlib.Path(__file__).parent
core = (HERE / "dars.js").read_text()

TEMPLATE = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Dual Affine Robinson–Schensted — interactive</title>
<style>
  :root{
    --bg:#ffffff; --ink:#15171a; --muted:#6b7280; --line:#e6e7ea;
    --card:#fbfbfc; --accent:#0072B2; --good:#0a7d33; --bad:#b00020;
  }
  *{box-sizing:border-box}
  body{margin:0;background:var(--bg);color:var(--ink);
    font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;font-size:14px;line-height:1.5}
  .wrap{max-width:1180px;margin:0 auto;padding:22px 20px 60px}
  h1{font-size:20px;margin:0 0 2px;font-weight:700}
  .sub{color:var(--muted);font-size:13px;margin-bottom:18px}
  .sub a{color:var(--accent)}
  .controls{display:flex;flex-wrap:wrap;gap:10px;align-items:center;margin-bottom:8px}
  input[type=text]{font:inherit;padding:8px 11px;border:1px solid var(--line);border-radius:8px;
    width:260px;background:#fff;color:var(--ink)}
  input[type=text]:focus{outline:2px solid #cfe6f3;border-color:var(--accent)}
  button{font:inherit;padding:7px 12px;border:1px solid var(--line);border-radius:8px;background:#fff;
    color:var(--ink);cursor:pointer}
  button:hover{background:#f3f4f6}
  .chip{padding:5px 9px;font-size:12px;border-radius:999px;background:#f1f3f5;border:1px solid var(--line)}
  .chip:hover{background:#e7eaee}
  label.opt{font-size:12px;color:var(--muted);display:inline-flex;gap:5px;align-items:center;cursor:pointer}
  .msg{min-height:20px;font-size:13px;margin:4px 0 14px}
  .msg.err{color:var(--bad)}
  .msg.ok{color:var(--muted)}
  .grid{display:grid;grid-template-columns:380px 1fr;gap:20px;align-items:start}
  @media(max-width:880px){.grid{grid-template-columns:1fr}}
  .card{border:1px solid var(--line);border-radius:12px;background:var(--card);padding:16px}
  .card h2{font-size:13px;text-transform:uppercase;letter-spacing:.04em;color:var(--muted);margin:0 0 12px}
  .row{display:flex;gap:26px;flex-wrap:wrap;align-items:flex-start}
  .blk{margin-bottom:14px}
  .blk .t{font-size:12px;color:var(--muted);margin-bottom:5px}
  .tabloid{display:inline-block}
  .trow{display:flex;gap:0;margin-bottom:3px}
  .cell{width:28px;height:28px;display:flex;align-items:center;justify-content:center;
    border:1.6px solid #999;border-right:none;font-weight:700;background:#fff}
  .trow .cell:last-child{border-right:1.6px solid #999}
  .young{display:inline-block}
  .yrow{display:flex}
  .yc{width:15px;height:15px;border:1px solid #c2c4c8;background:#eef0f2}
  .kv{display:flex;gap:8px;flex-wrap:wrap;font-size:13px;margin-top:2px}
  .kv b{font-weight:700}
  .pill{padding:2px 8px;border-radius:6px;background:#eef2f5;font-size:12px}
  .pill.good{background:#e7f6ec;color:var(--good)}
  .legend{display:flex;gap:14px;flex-wrap:wrap;font-size:12px;color:var(--muted);margin:0 0 10px}
  .legend i{display:inline-block;width:12px;height:12px;border-radius:3px;margin-right:5px;vertical-align:-1px}
  .diagwrap{position:relative;overflow:auto;max-height:620px;border:1px solid var(--line);border-radius:8px;background:#fff}
  .diagram{display:block}
  .sl{transition:opacity .08s,stroke-width .08s;cursor:pointer}
  .diagram.hovering .sl{opacity:.13}
  .diagram.hovering .sl.hl{opacity:1;stroke-width:3.6}
  .tip{position:fixed;pointer-events:none;background:#15171a;color:#fff;padding:5px 8px;border-radius:6px;
    font-size:12px;opacity:0;transition:opacity .1s;z-index:9;white-space:nowrap}
  .foot{margin-top:18px;font-size:12px;color:var(--muted)}
  .selftest{font-size:12px}
  .selftest.ok{color:var(--good)} .selftest.bad{color:var(--bad)}
  .lambdatab{font-size:12px;border-collapse:collapse;margin-top:6px}
  .lambdatab td,.lambdatab th{padding:2px 8px;text-align:left;border-bottom:1px solid var(--line)}
  .lambdatab tr.stable td{font-weight:700;color:var(--accent)}
  code{background:#f1f3f5;padding:1px 5px;border-radius:5px}
</style>
</head>
<body>
<div class="wrap">
  <h1>Dual Affine Robinson–Schensted</h1>
  <div class="sub">An interactive calculator for the map
    <code>w &#8614; (P&#772;, Q&#772;, &#955;, N&#8320;)</code> of Huang &amp; Zhang
    (<a href="https://arxiv.org/abs/2605.20383" target="_blank" rel="noopener">arXiv:2605.20383</a>).
    Type the window of an extended affine permutation.</div>

  <div class="controls">
    <input id="win" type="text" value="10, 3, -3, 12" autocomplete="off" spellcheck="false"
           aria-label="affine permutation window">
    <button id="rand">Random</button>
    <span style="width:8px"></span>
    <button class="chip" data-ex="10, 3, -3, 12">paper [10,3,&#8722;3,12]</button>
    <button class="chip" data-ex="4, 1, -2, 7">[4,1,&#8722;2,7]</button>
    <button class="chip" data-ex="3, 1, 4, 2">finite [3,1,4,2]</button>
    <button class="chip" data-ex="2, 0, 6, 4, -2">[2,0,6,4,&#8722;2]</button>
    <button class="chip" data-ex="5">[5]</button>
    <span style="flex:1"></span>
    <label class="opt"><input type="checkbox" id="optBoundary" checked> west labels</label>
    <label class="opt"><input type="checkbox" id="optEdges"> edge labels</label>
  </div>
  <div id="msg" class="msg ok"></div>

  <div class="grid">
    <div class="card" id="result"></div>
    <div class="card">
      <h2>Affine growth diagram</h2>
      <div class="legend" id="legend"></div>
      <div class="diagwrap" id="diagwrap"><div id="diag"></div></div>
      <div style="font-size:12px;color:var(--muted);margin-top:8px">
        Hover a shadow line to highlight it. Marks <b>&#9679;</b> are tiles with <code>w(j)=i</code>;
        the bold box is the first stable window <code>&#937;<sub>N&#8320;</sub></code>.</div>
    </div>
  </div>

  <div class="foot">
    Tabloid row <i>r</i> is drawn in the colour of shadow-line colour <i>r</i> — the same colour as in
    the diagram. <span id="selftest" class="selftest"></span>
  </div>
</div>
<div class="tip" id="tip"></div>

<script>
/*__CORE__*/
</script>

<script>
(function(){
  "use strict";
  var $=function(s){return document.querySelector(s);};
  var winEl=$("#win"), msg=$("#msg"), result=$("#result"), diag=$("#diag"),
      legend=$("#legend"), tip=$("#tip"), diagram=null, lineInfo=null;

  function parseWindow(s){
    var parts=s.trim().split(/[\s,]+/).filter(function(x){return x.length;});
    if(!parts.length) throw new Error("enter a window, e.g. 10, 3, -3, 12");
    return parts.map(function(x){
      if(!/^-?\d+$/.test(x)) throw new Error("not an integer: \""+x+"\"");
      return parseInt(x,10);
    });
  }

  function cell(v,color){ return '<div class="cell" style="border-color:'+color+';color:'+color+'">'+v+'</div>'; }
  function tabloidHTML(rows){
    if(!rows.length) return '<span style="color:var(--muted)">&#8709;</span>';
    var h='<div class="tabloid">';
    for(var r=0;r<rows.length;r++){
      var color=DARS.colorHex(r+1);
      h+='<div class="trow">'+rows[r].map(function(v){return cell(v,color);}).join("")+'</div>';
    }
    return h+'</div>';
  }
  function youngHTML(lam){
    if(!lam.length) return '<span style="color:var(--muted)">&#8709;</span>';
    var h='<div class="young">';
    for(var r=0;r<lam.length;r++){ h+='<div class="yrow">'; for(var c=0;c<lam[r];c++) h+='<div class="yc"></div>'; h+='</div>'; }
    return h+'</div>';
  }
  function lambdaTable(w,N0){
    var Nf=DARS.firstFullWindow(w), lam={}, rows="";
    for(var m=Nf;m<=N0+1;m++) lam[m]=DARS.lambdaM(w,m);
    for(var m2=Nf;m2<=N0;m2++){
      var mu=DARS.diffComposition(lam[m2+1],lam[m2]);
      var mu2=DARS.diffComposition(lam[m2+2]||DARS.lambdaM(w,m2+2),lam[m2+1]);
      var stable=DARS.isPartition(mu)&&DARS.eqArr(mu,mu2);
      rows+='<tr class="'+(m2===N0?'stable':'')+'"><td>'+m2+'</td><td>'+DARS.partStr(lam[m2])+
            '</td><td>'+DARS.partStr(mu)+'</td><td>'+(stable?'yes &#9664;':'no')+'</td></tr>';
    }
    return '<table class="lambdatab"><tr><th>m</th><th>&#955;<sup>m</sup></th>'+
           '<th>&#956;<sup>m</sup>=&#955;<sup>m+1</sup>&#8722;&#955;<sup>m</sup></th><th>stable?</th></tr>'+rows+'</table>';
  }

  function renderResult(w,res){
    var n=w.n, ok=true, back="";
    try{ var b=DARS.dualAffineRSInverse(res.Pbar,res.Qbar,res.lam,res.N0,n); ok=(JSON.stringify(b.w)===JSON.stringify(w.w)); back=b.windowStr(); }
    catch(e){ ok=false; back="error"; }
    var idxRel=DARS.partStr(res.lam)+', |&#955;|='+res.lam.reduce(function(a,b){return a+b;},0)+
      ' = n(N&#8320;&#8722;2)&#8722;i = '+n+'&#183;'+(res.N0-2)+'&#8722;'+res.index+' = '+(n*(res.N0-2)-res.index);
    result.innerHTML=
      '<h2>RS('+w.windowStr().replace(/-/g,'&#8722;')+')</h2>'+
      '<div class="kv" style="margin-bottom:14px"><span class="pill">index i = '+res.index+'</span>'+
        '<span class="pill">&#956; = shape = '+DARS.partStr(res.mu)+'</span>'+
        '<span class="pill">N&#8320; = '+res.N0+'</span></div>'+
      '<div class="row">'+
        '<div class="blk"><div class="t">P&#772; (east boundary)</div>'+tabloidHTML(res.Pbar)+'</div>'+
        '<div class="blk"><div class="t">Q&#772; (north boundary)</div>'+tabloidHTML(res.Qbar)+'</div>'+
      '</div>'+
      '<div class="blk"><div class="t">&#955; = '+DARS.partStr(res.lam)+'</div>'+youngHTML(res.lam)+'</div>'+
      '<div class="blk"><div class="t">stable-window search</div>'+lambdaTable(w,res.N0)+'</div>'+
      '<div class="kv"><span class="pill">'+idxRel+'</span></div>'+
      '<div class="kv" style="margin-top:8px"><span class="pill '+(ok?'good':'')+'">'+
        'RS&#8224; recovers w: '+back.replace(/-/g,'&#8722;')+(ok?' &#10003;':' &#10007;')+'</span></div>';
  }

  function renderLegend(N){
    var h="";
    for(var c=1;c<=N;c++) h+='<span><i style="background:'+DARS.colorHex(c)+'"></i>colour '+c+'</span>';
    legend.innerHTML=h||'<span>(no shadow lines)</span>';
  }

  function compute(){
    var s=winEl.value, w;
    try{ w=new DARS.AffinePerm(parseWindow(s)); }
    catch(e){ msg.className="msg err"; msg.textContent=e.message; return; }
    // guard against pathologically large diagrams
    try{
      var fs=DARS.findFirstStableWindow(w);
      var Wmin=Math.min.apply(null,w.w);
      var rows=(fs.N0+1)*w.n-(Wmin-1);
      if(rows>320){ msg.className="msg err"; msg.textContent="diagram too large to draw interactively (N₀="+fs.N0+"); try smaller shifts."; return; }
    }catch(e){ msg.className="msg err"; msg.textContent=e.message; return; }

    var out;
    try{ out=DARS.svgDiagram(w,{scale:20,showLabels:$("#optBoundary").checked,showEdges:$("#optEdges").checked}); }
    catch(e){ msg.className="msg err"; msg.textContent="error: "+e.message; return; }
    msg.className="msg ok"; msg.textContent="w ∈ Ŝ"+sub(w.n)+"^("+out.res.index+"),  N₀ = "+out.res.N0+",  "+out.res.diagram.N+" shadow-line colour(s).";
    diagram=out.res.diagram; lineInfo=out.lineInfo;
    renderResult(w,out.res);
    renderLegend(out.res.diagram.N);
    diag.innerHTML=out.svg;
    var svg=diag.querySelector("svg"); if(svg){ svg.classList.add("diagram"); wireHover(svg); }
  }
  function sub(k){ return DARS.sub(k); }

  function wireHover(svg){
    svg.addEventListener("mousemove",function(ev){
      var t=ev.target, lid=t&&t.getAttribute&&t.getAttribute("data-line");
      if(lid){
        if(svg.__lid!==lid){
          svg.classList.add("hovering");
          var all=svg.querySelectorAll(".sl");
          for(var i=0;i<all.length;i++) all[i].classList.toggle("hl",all[i].getAttribute("data-line")===lid);
          svg.__lid=lid;
        }
        var inf=lineInfo&&lineInfo[lid];
        if(inf){ tip.style.opacity="1"; tip.textContent="shadow line · colour "+inf.color+" · label "+inf.label;
          tip.style.left=(ev.clientX+12)+"px"; tip.style.top=(ev.clientY+12)+"px"; }
      }else{ clearHover(svg); }
    });
    svg.addEventListener("mouseleave",function(){ clearHover(svg); });
  }
  function clearHover(svg){ svg.classList.remove("hovering"); svg.__lid=null; tip.style.opacity="0";
    var all=svg.querySelectorAll(".sl.hl"); for(var i=0;i<all.length;i++) all[i].classList.remove("hl"); }

  // events
  var timer=null;
  winEl.addEventListener("input",function(){ clearTimeout(timer); timer=setTimeout(compute,120); });
  $("#optBoundary").addEventListener("change",compute);
  $("#optEdges").addEventListener("change",compute);
  document.querySelectorAll(".chip").forEach(function(b){ b.addEventListener("click",function(){ winEl.value=b.getAttribute("data-ex"); compute(); }); });
  $("#rand").addEventListener("click",function(){
    var n=2+Math.floor(Math.random()*5), base=[]; for(var i=1;i<=n;i++) base.push(i);
    for(var k=n-1;k>0;k--){ var j=Math.floor(Math.random()*(k+1)); var tmp=base[k];base[k]=base[j];base[j]=tmp; }
    var win=base.map(function(v){ return v+n*(Math.floor(Math.random()*6)-2); });
    winEl.value=win.join(", "); compute();
  });

  // built-in self-test (mirrors the Python ground truth)
  (function(){
    var st=$("#selftest"), pass=true, detail="";
    try{
      var w=new DARS.AffinePerm([10,3,-3,12]); var r=DARS.dualAffineRS(w);
      var okPaper=JSON.stringify(r.Pbar)==="[[1,3],[2],[4]]"&&JSON.stringify(r.Qbar)==="[[1,2],[3],[4]]"&&JSON.stringify(r.lam)==="[6,6,5]"&&r.N0===7;
      // round-trip on a few
      var trips=[[4,1,-2,7],[3,1,4,2],[2,0,6,4,-2],[5]];
      var allTrip=trips.every(function(win){ var ww=new DARS.AffinePerm(win); var rr=DARS.dualAffineRS(ww);
        var bb=DARS.dualAffineRSInverse(rr.Pbar,rr.Qbar,rr.lam,rr.N0,ww.n); return JSON.stringify(bb.w)===JSON.stringify(win); });
      pass=okPaper&&allTrip; detail=pass?"self-test passed (paper example + round-trips)":"self-test FAILED";
    }catch(e){ pass=false; detail="self-test error: "+e.message; }
    st.className="selftest "+(pass?"ok":"bad"); st.textContent="· "+detail+(pass?" ✓":" ✗");
  })();

  compute();
})();
</script>
</body>
</html>
"""

out = TEMPLATE.replace("/*__CORE__*/", core)
(HERE / "applet.html").write_text(out)
print("wrote applet.html  (" + str(len(out)) + " bytes)")
