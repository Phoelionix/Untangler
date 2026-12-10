#!/usr/bin/env python3
"""
Write an interactive webpage (connectivity.html) of a finished compare_connectivity.py run.

    python claude_scripts/connectivity_webpage.py MODEL.pdb REFERENCE.pdb [--out-dir DIR]

Give the same arguments as the compare_connectivity.py run. The page shows what connectivity.png
shows, in a 3D viewer you can rotate and zoom, plus the summary and a table of the places where
the connectivity differs (click a row to go to it). The page is self-contained: three.js
(three.min.js, copied from UntangleCoot/DensityFirst/showcase) is written into it, so it opens offline.
"""
import argparse
import json
import os
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.append(str(HERE.parent))

ARTIFACT_SEARCH_META = ('<meta name="claude:search" content="An interactive 3D comparison of how the conformers of two '
                        'multi-conformer protein models are connected. Rotate and zoom the structure, toggle the highlighted '
                        'bonds, and click a row of the table to go to a place where the connectivity differs.">')


def model_atoms(pdb_path):
    """A model's non-water, non-hydrogen atoms, as columns (as showcase.py packs a model)."""
    from UntangleFunctions import PDB_Atom_Entry
    with open(pdb_path) as f:
        entries = [PDB_Atom_Entry(line) for line in f]
    atoms = [P for P in entries if P.valid and not P.is_anisou_record and not P.is_water()
             and not P.atom_name.startswith("H")]
    return dict(
        xyz=[round(float(v), 3) for P in atoms for v in P.coord],
        al=[P.altloc.strip() for P in atoms],
        rs=[int(P.res_num) for P in atoms],
        rn=[P.res_name for P in atoms],
        nm=[P.atom_name for P in atoms],
        el=[P.atom_entry[76:78].strip() or P.atom_name[0] for P in atoms],
    )


def hex_color(pymol_color, dull=0):
    # dull: the fraction of mid-grey mixed in
    from pymol import cmd
    return "#" + "".join(f"{round(255 * ((1 - dull) * v + dull * 0.5)):02x}" for v in cmd.get_color_tuple(pymol_color))


def write_webpage(model_path, reference_path, out_dir=None, artifact=False):
    # artifact: for publishing as a claude.ai artifact (adds a search description; writes connectivity_artifact.html)
    from compare_connectivity import result_paths, conformer_colors
    from LinearOptimizer.OrderedAtomLookup import OrderedAtomLookup

    paths = result_paths(model_path, reference_path, out_dir)
    with open(paths["connections"]) as f:
        connections = json.load(f)
    with open(paths["summary"]) as f:
        summary = f.read()

    # Every changed bond, with each of its conformer bonds and whether compare_connectivity.py's tolerances show it.
    # Bad connections are in the model's coordinates (the model's altlocs, as in the ChangedBonds file); reference
    # connections are the reference's own bonds, atom1 L - atom2 L in the reference's coordinates.
    lookups = {k: OrderedAtomLookup(paths[k], waters=False, check_consecutive_resnums=False).better_dict
               for k in ("fmtd_model", "fmtd_reference")}
    xyz = lambda k, r, n, a: [round(float(v), 3) for v in lookups[k][r][n][a].get_coord()]
    places = []
    for b in connections["changed_bonds"]:
        (r1, n1), (r2, n2) = b["atoms"]
        places.append(dict(
            bm=b["bond_model"], br=b["bond_reference"], z=b["bond_z"], res=[r1, r2],
            bad=[dict(c=e["conformer"], a=round(e["max_angle"], 1), m=round(e["min_match"], 2), s=e["shown"],   # bad
                      seg=[xyz("fmtd_model", r1, n1, e["conformer"]), xyz("fmtd_model", r2, n2, e["conformer"])]) for e in b["bad"]],
            ref=[dict(p=",".join(e["pair"]), s=e["shown"],                                                     # reference
                      seg=[xyz("fmtd_reference", r1, n1, e["conformer"]), xyz("fmtd_reference", r2, n2, e["conformer"])])
                 for e in b["reference"]],
        ))

    atoms = model_atoms(paths["swapped_model"])
    # conformers duller than PyMOL's, so the bad connections' red stands out
    colors = {a: hex_color(c, dull=0.4) for a, c in conformer_colors(sorted(set(atoms["al"]) - {""})).items()}
    bad_color = hex_color("red")

    data = dict(
        title=f"{os.path.basename(model_path)} vs {os.path.basename(reference_path)}",
        model=model_path, reference=reference_path, tolerances=connections["tolerances"],
        atoms=atoms, reference_xyz=model_atoms(paths["fmtd_reference"])["xyz"],
        colors=colors, bad_color=bad_color, places=places, summary=summary,
    )
    page = (TEMPLATE
            .replace("<!--SEARCH_META-->", ARTIFACT_SEARCH_META if artifact else "")
            .replace("/*THREE_JS*/", (HERE / "three.min.js").read_text())
            .replace("/*DATA_JSON*/null", json.dumps(data, separators=(",", ":")).replace("</", "<\\/")))
    out_path = paths["webpage"][:-5] + "_artifact.html" if artifact else paths["webpage"]
    with open(out_path, "w") as f:
        f.write(page)
    print(f"Written {out_path}")
    return out_path


# Layout, viewer and controls follow UntangleCoot/DensityFirst/showcase/template.html
TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Connectivity comparison</title>
<!--SEARCH_META-->
<style>
:root{color-scheme:light dark;--bg:light-dark(#e9eaec,#141517);--card:light-dark(#f6f6f7,#1d1f22);--ink:light-dark(#111214,#e8e9eb);
 --mute:light-dark(#5b5f66,#9aa0a8);--line:light-dark(#cfd2d6,#30343a);--acc:#ff4f00}
*{box-sizing:border-box;min-width:0}
body{margin:0;background:var(--bg);color:var(--ink);font:15px/1.5 system-ui,-apple-system,"Segoe UI",sans-serif}
.main{display:grid;grid-template-columns:minmax(0,7fr) minmax(0,5fr);gap:20px;padding:16px max(2vw,12px);max-width:1600px;margin:0 auto}
@media(max-width:980px){.main{grid-template-columns:minmax(0,1fr)}.viewer{position:relative!important;top:0!important}}
h1{font-size:24px;line-height:1.15;margin:0 0 6px;font-weight:600}
h2{font-size:17px;margin:18px 0 6px;font-weight:600}
.mute{color:var(--mute)}code{font-size:13px;overflow-wrap:anywhere}
.bar{display:flex;flex-wrap:wrap;gap:8px 14px;align-items:center;margin-bottom:10px;font-size:14px}
button{font:inherit;font-size:14px;color:var(--ink);background:var(--card);border:1px solid var(--line);border-radius:6px;padding:6px 10px;min-height:36px;cursor:pointer}
button:hover{border-color:var(--ink)}
.viewer{position:sticky;top:12px;align-self:start}
.stage{position:relative;height:min(80vh,820px);min-height:380px;background:#000;border-radius:8px;overflow:hidden;touch-action:none;user-select:none}
.stage canvas{position:absolute;inset:0;width:100%;height:100%}
.info{position:absolute;left:10px;bottom:10px;right:10px;font-size:13px;color:#e8e9eb;pointer-events:none;text-shadow:0 1px 2px #000}
.ctl{display:flex;flex-wrap:wrap;gap:6px 18px;margin-top:10px;font-size:14px}
.ctl label{display:flex;align-items:center;gap:6px;white-space:nowrap}.ctl input[type=range]{width:160px;accent-color:var(--acc)}
.legend{display:flex;flex-wrap:wrap;gap:4px 12px;font-size:13px;margin-top:8px}
.legend i,.sw{display:inline-block;width:12px;height:12px;border-radius:2px;vertical-align:-1px;margin-right:4px;border:1px solid #888}
.tablewrap{max-height:calc(100vh - 260px);overflow:auto;border:1px solid var(--line);border-radius:6px}
@media(max-width:980px){.tablewrap{max-height:60vh}}
table{border-collapse:collapse;font-size:12.5px;width:100%;font-variant-numeric:tabular-nums}
th,td{border-bottom:1px solid var(--line);padding:3px 6px;text-align:left;white-space:nowrap}
th{position:sticky;top:0;background:var(--card)}
tbody tr{cursor:pointer}tbody tr:hover{background:var(--card)}tr.on{outline:2px solid var(--acc);outline-offset:-2px}
[hidden]{display:none!important}
select{font:inherit;font-size:14px;color:var(--ink);background:var(--card);border:1px solid var(--line);border-radius:6px;padding:6px 10px;min-height:36px;cursor:pointer}
.cards{display:grid;grid-template-columns:repeat(auto-fill,minmax(150px,1fr));gap:8px;max-height:calc(100vh - 260px);overflow:auto;padding-right:4px}
@media(max-width:980px){.cards{max-height:60vh}}
.card{display:block;width:100%;text-align:left;padding:6px;border-radius:8px}.card.on{border-color:var(--acc);box-shadow:0 0 0 1px var(--acc)}
.card .ct{display:flex;justify-content:space-between;gap:6px;font-size:13px;font-weight:600}.card .ct small{font-weight:400;color:var(--mute);white-space:nowrap}
.card canvas{width:100%;aspect-ratio:1;display:block;border-radius:5px;background:#000;margin:4px 0}
.card .num{font-size:12px;color:var(--mute);font-variant-numeric:tabular-nums}
details{margin-top:14px}summary{cursor:pointer;margin-bottom:8px}
pre{font-size:12px;background:var(--card);border:1px solid var(--line);border-radius:6px;padding:8px;overflow:auto}
</style>
</head>
<body>
<div class="main">
 <section class="viewer" aria-label="3D viewer">
  <div class="bar">
   <button id="prev" title="Previous place ([)">◀</button>
   <button id="next" title="Next place (])">▶</button>
   <button id="reset">Show whole model</button>
   <span class="mute">Drag: rotate · Shift/right-drag: pan · Wheel: zoom · Click an atom: centre on it</span>
  </div>
  <div class="stage" id="stage"><div class="info" id="info"></div></div>
  <div class="ctl">
   <label><input type="checkbox" id="showLines" checked> Model, coloured by conformer</label>
   <label><input type="checkbox" id="showRed" checked> <i class="sw" id="badsw"></i>Bad connections (the model's)</label>
   <label><input type="checkbox" id="filterRed" checked> Filter bad connections</label>
   <label><input type="checkbox" id="showWhite"> <i class="sw" style="background:#fff"></i>Reference connections (may not align w/ bad conn.)</label>
   <label><input type="checkbox" id="filterWhite" checked> Filter reference connections</label>
   <label><input type="checkbox" id="showRefAtoms"> <i class="sw" style="background:#fff;border-radius:50%"></i>Reference atoms</label>
   <label>Slab ± <input type="range" id="slab" min="2" max="150" step="0.5" value="150"><output id="oslab"></output></label>
  </div>
  <div class="legend" id="legend"></div>
 </section>
 <section aria-label="Changed bonds">
  <h1 id="h1">Connectivity comparison</h1>
  <div id="files" class="mute"></div>
  <h2 id="placesh"></h2>
  <div class="bar">
   <label>Show <select id="view"><option value="cards">cartoons</option><option value="table">table</option></select></label>
   <b id="hint"></b>
  </div>
  <div class="cards" id="cards"></div>
  <div class="tablewrap" id="tablewrap" hidden><table>
   <thead><tr><th>#</th><th>Bond (model)</th><th>Bond (reference)</th><th>Bad connections</th><th>Reference connections</th><th>Bond Z</th><th>Max angle</th><th>Min match</th></tr></thead>
   <tbody id="rows"></tbody>
  </table></div>
  <details>
  <summary>Untested information</summary>
  <p class="mute" style="margin:0 0 8px">Cartoons: the changed bond's residues, flattened onto their plane and coloured by conformer as in the viewer; grey: other atoms within ±1.6 Å of that plane; red: bad connections. Conformer letters are the model's. Bad connections: the model's conformer bonds that differ from the reference. Reference connection X,Y: the reference bonds model conformer X of the first atom to model conformer Y of the second atom; it is drawn as the reference's own bond, in the reference's coordinates. The filters hide conformer bonds within compare_connectivity.py's tolerances (<span id="tol"></span>). Max angle: largest angle (°) at an atom between the reference's bond and the bad connection, both in the reference's coordinates. Min match: smallest distance (Å) from an atom to the reference atom it was matched to.</p>
  <h2>Summary</h2>
  <pre id="summary"></pre>
  </details>
 </section>
</div>
<script>/*THREE_JS*/</script>
<script>const D=/*DATA_JSON*/null;</script>
<script>
{
const $=s=>document.querySelector(s);
const esc=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const reduce=matchMedia('(prefers-reduced-motion: reduce)').matches;
const A=D.atoms,N=A.al.length,P=A.xyz,PL=D.places,SHARED='#bbbbbb';
const colour=i=>D.colors[A.al[i]]||SHARED;

/* ---------- text ---------- */
document.title='Connectivity: '+D.title;$('#h1').textContent='Connectivity: '+D.title;
$('#files').innerHTML=`Model: <code>${esc(D.model)}</code><br>Reference: <code>${esc(D.reference)}</code>`;
const T=D.tolerances;
$('#tol').textContent=`angle tolerance ${T.angle_tolerance}°, match radius ${T.match_radius} Å, stretch size ${T.stretch_size}, shift tolerance ${T.shift_tolerance} Å`;
$('#summary').textContent=D.summary;
$('#legend').innerHTML='Conformers (as in the reference): '+Object.entries(D.colors).map(([a,c])=>`<span><i style="background:${c}"></i>${esc(a)}</span>`).join('')
 +`<span><i style="background:${D.bad_color}"></i>Bad connection</span><span><i style="background:#fff"></i>Reference connection</span>`;
$('#badsw').style.background=D.bad_color;
// the conformer bonds currently drawn: all of them, or only the shown ones when that colour's filter is ticked
const badOf=p=>p.bad.filter(e=>!$('#filterRed').checked||e.s),refOf=p=>p.ref.filter(e=>!$('#filterWhite').checked||e.s);
let rows=[],cur=null;  // rows: the places listed in the cartoons and the table (those with a bad connection drawn)
function buildPlaces(){
 rows=PL.map((p,i)=>i).filter(i=>badOf(PL[i]).length);cur=null;
 $('#placesh').textContent=`Changed bonds (${rows.length} of ${PL.length})`;
 $('#rows').innerHTML=rows.map((i,k)=>{const p=PL[i],bad=badOf(p),ref=refOf(p);
  return `<tr data-k="${k}"><td>${k+1}</td><td>${esc(p.bm)}</td><td>${esc(p.br)}</td><td>${esc(bad.map(e=>e.c).join(''))}</td><td>${esc(ref.map(e=>e.p).join(' ')||'-')}</td><td>${esc(p.z.replace('->','→'))}</td><td>${Math.max(...bad.map(e=>e.a)).toFixed(1)}</td><td>${Math.min(...bad.map(e=>e.m)).toFixed(2)}</td></tr>`}).join('');
 $('#cards').innerHTML=rows.map((i,k)=>{const p=PL[i];
  return `<button class="card" data-k="${k}"><div class="ct">#${k+1} ${esc(p.bm)}<small>bad: ${esc(badOf(p).map(e=>e.c).join(''))}</small></div><canvas></canvas><div class="num">Bond Z ${esc(p.z.replace('->','→'))}</div></button>`}).join('');
 drawCards();
}
function setView(){
 const cards=$('#view').value==='cards';
 $('#cards').hidden=!cards;$('#tablewrap').hidden=cards;
 $('#hint').textContent=cards?'Click a cartoon to go to it.':'Click a row to go to it.';
 drawCards();
 if(cur!==null)$(`#${cards?'cards':'rows'} [data-k="${cur}"]`).scrollIntoView({block:'nearest'});
}
$('#view').addEventListener('change',setView);

/* ---------- bonds: by distance within a conformer (and to shared atoms), as showcase's findBonds ---------- */
function findBonds(){
 const cs=2.3,cell=new Map(),key=(a,b,c)=>((a+512)*1024+(b+512))*1024+(c+512),out=[];
 for(let i=0;i<N;i++){const k=key(Math.floor(P[3*i]/cs),Math.floor(P[3*i+1]/cs),Math.floor(P[3*i+2]/cs));if(!cell.has(k))cell.set(k,[]);cell.get(k).push(i)}
 for(let i=0;i<N;i++){
  const cx=Math.floor(P[3*i]/cs),cy=Math.floor(P[3*i+1]/cs),cz=Math.floor(P[3*i+2]/cs);
  for(let dx=-1;dx<=1;dx++)for(let dy=-1;dy<=1;dy++)for(let dz=-1;dz<=1;dz++){
   const l=cell.get(key(cx+dx,cy+dy,cz+dz));if(!l)continue;
   for(const j of l){
    if(j<=i)continue;const a=A.al[i],b=A.al[j];if(a&&b&&a!==b)continue;
    const ddx=P[3*i]-P[3*j],ddy=P[3*i+1]-P[3*j+1],ddz=P[3*i+2]-P[3*j+2],d2=ddx*ddx+ddy*ddy+ddz*ddz;
    const S=A.el[i]==='S'||A.el[j]==='S',max=S?2.15:1.95;if(d2>max*max||d2<0.16)continue;
    const same=A.rs[i]===A.rs[j];
    const pep=(A.nm[i]==='C'&&A.nm[j]==='N'&&A.rs[j]===A.rs[i]+1)||(A.nm[j]==='C'&&A.nm[i]==='N'&&A.rs[i]===A.rs[j]+1);
    const ss=A.nm[i]==='SG'&&A.nm[j]==='SG';
    if(same||pep||ss)out.push(i,j);
   }
  }
 }
 return out;
}

/* ---------- 3D viewer ---------- */
const stage=$('#stage'),renderer=new THREE.WebGLRenderer({antialias:true});
renderer.setPixelRatio(Math.min(devicePixelRatio||1,2));renderer.setClearColor(0x000000);
stage.prepend(renderer.domElement);
const cam=new THREE.PerspectiveCamera(30,1,0.5,1000);
const view={target:new THREE.Vector3(),dist:60,quat:new THREE.Quaternion()};
const scene=new THREE.Scene();scene.fog=new THREE.Fog(0x000000,10,60);
scene.add(new THREE.AmbientLight(0xffffff,0.55));const light=new THREE.DirectionalLight(0xffffff,0.75);scene.add(light);
const sphG=new THREE.SphereGeometry(1,10,8),tmpM=new THREE.Matrix4(),tmpQ=new THREE.Quaternion(),Y=new THREE.Vector3(0,1,0),col=new THREE.Color();
const V=(a,i=0)=>new THREE.Vector3(a[i],a[i+1],a[i+2]);
// balls: pts = [[position,colour]]
function balls(pts,radius){
 const ball=new THREE.InstancedMesh(sphG,new THREE.MeshLambertMaterial(),Math.max(1,pts.length));ball.count=pts.length;
 pts.forEach(([E,c],t)=>{tmpM.compose(E,new THREE.Quaternion(),new THREE.Vector3(radius,radius,radius));ball.setMatrixAt(t,tmpM);ball.setColorAt(t,col.set(c))});
 scene.add(ball);return ball;
}
// sticks: segs = [[A,B,colour of A's half,colour of B's half]], each drawn as two half-cylinders, plus a ball at each end
function sticks(segs,radius){
 const g=new THREE.Group(),n=Math.max(1,segs.length);
 const cyl=new THREE.InstancedMesh(new THREE.CylinderGeometry(radius,radius,1,8,1,true),new THREE.MeshLambertMaterial(),2*n);cyl.count=2*segs.length;
 segs.forEach(([a,b,ca,cb],t)=>{
  const mid=a.clone().add(b).multiplyScalar(0.5),dir=b.clone().sub(a),len=dir.length();dir.normalize();tmpQ.setFromUnitVectors(Y,dir);
  [[a,ca],[b,cb]].forEach(([E,c],h)=>{
   tmpM.compose(E.clone().add(mid).multiplyScalar(0.5),tmpQ,new THREE.Vector3(1,len/2,1));cyl.setMatrixAt(2*t+h,tmpM);cyl.setColorAt(2*t+h,col.set(c))})});
 g.add(cyl,balls(segs.flatMap(([a,b,ca,cb])=>[[a,ca],[b,cb]]),radius));scene.add(g);return g;
}
const B=findBonds(),modelSegs=[];
for(let t=0;t<B.length;t+=2){const i=B[t],j=B[t+1];modelSegs.push([V(P,3*i),V(P,3*j),colour(i),colour(j)])}
const segsOf=(es,c)=>es.map(e=>[V(e.seg[0]),V(e.seg[1]),c,c]);
const lines=sticks(modelSegs,0.07),
 red={all:sticks(segsOf(PL.flatMap(p=>p.bad),D.bad_color),0.2),shown:sticks(segsOf(PL.flatMap(p=>p.bad.filter(e=>e.s)),D.bad_color),0.2)},
 white={all:sticks(segsOf(PL.flatMap(p=>p.ref),'#ffffff'),0.1),shown:sticks(segsOf(PL.flatMap(p=>p.ref.filter(e=>e.s)),'#ffffff'),0.1)},
 refAtoms=balls(Array.from({length:D.reference_xyz.length/3},(_,i)=>[V(D.reference_xyz,3*i),'#ffffff']),0.15);
function showLayers(){
 lines.visible=$('#showLines').checked;refAtoms.visible=$('#showRefAtoms').checked;
 for(const [L,show,filter] of [[red,'#showRed','#filterRed'],[white,'#showWhite','#filterWhite']]){
  L.all.visible=$(show).checked&&!$(filter).checked;L.shown.visible=$(show).checked&&$(filter).checked}
 dirty();
}
['#showLines','#showRed','#showWhite','#showRefAtoms'].forEach(id=>$(id).addEventListener('change',showLayers));
['#filterRed','#filterWhite'].forEach(id=>$(id).addEventListener('change',()=>{buildPlaces();showLayers()}));
$('#slab').addEventListener('input',()=>{$('#oslab').textContent=(+$('#slab').value).toFixed(1)+' Å';place()});$('#oslab').textContent=$('#slab').value+' Å';

/* ---------- cartoons: each changed bond's residues flattened onto their plane, as showcase's residue sketches (no map) ---------- */
const SLAB_W=1.6,CART_R=5;  // half-thickness (Å) of the slab the grey neighbours are drawn from; radius (Å) of the residue atoms that set the plane
const RES=new Map();for(let i=0;i<N;i++){if(!RES.has(A.rs[i]))RES.set(A.rs[i],[]);RES.get(A.rs[i]).push(i)}
const FR=new Map();  // place index -> frame
function frame(p){
 const ends=[...p.bad,...p.ref].flatMap(e=>e.seg),c=[0,1,2].map(d=>ends.reduce((s,q)=>s+q[d],0)/ends.length);
 const pts=[...new Set(p.res)].flatMap(r=>RES.get(r)||[]).map(i=>[0,1,2].map(d=>P[3*i+d]-c[d])).filter(q=>Math.hypot(...q)<=CART_R);
 const C=[[0,0,0],[0,0,0],[0,0,0]];
 for(const q of pts)for(let a=0;a<3;a++)for(let b=0;b<3;b++)C[a][b]+=q[a]*q[b];
 const mul=v=>[0,1,2].map(a=>C[a][0]*v[0]+C[a][1]*v[1]+C[a][2]*v[2]),nrm=v=>{const l=Math.hypot(...v)||1;return v.map(x=>x/l)},dot=(u,v)=>u[0]*v[0]+u[1]*v[1]+u[2]*v[2];
 let e1=nrm([1,0.3,0.2]);for(let t=0;t<60;t++)e1=nrm(mul(e1));
 let e2=nrm([0.2,1,0.4]);for(let t=0;t<60;t++){e2=mul(e2);const d=dot(e2,e1);e2=nrm(e2.map((x,i)=>x-d*e1[i]))}
 const e3=[e1[1]*e2[2]-e1[2]*e2[1],e1[2]*e2[0]-e1[0]*e2[2],e1[0]*e2[1]-e1[1]*e2[0]];
 let half=3;for(const q of pts)half=Math.max(half,Math.abs(dot(q,e1))+1,Math.abs(dot(q,e2))+1);
 return{c,e1,e2,e3,half};
}
function cartoon(cv,p,f){
 const dpr=Math.min(devicePixelRatio||1,2),S=Math.round((cv.clientWidth||150)*dpr);cv.width=cv.height=S;
 const g=cv.getContext('2d'),sc=S/(2*f.half),mine=new Set([...new Set(p.res)].flatMap(r=>RES.get(r)||[]));
 const pr=q=>{const d=[q[0]-f.c[0],q[1]-f.c[1],q[2]-f.c[2]],dt=e=>d[0]*e[0]+d[1]*e[1]+d[2]*e[2];return[(f.half+dt(f.e1))*sc,(f.half-dt(f.e2))*sc,dt(f.e3)]};
 const at=i=>pr([P[3*i],P[3*i+1],P[3*i+2]]),R2=(1.5*f.half+2)**2,near=i=>(P[3*i]-f.c[0])**2+(P[3*i+1]-f.c[1])**2+(P[3*i+2]-f.c[2])**2<R2;
 const inSq=q=>q[0]>-0.1*S&&q[0]<1.1*S&&q[1]>-0.1*S&&q[1]<1.1*S,inSlab=q=>Math.abs(q[2])<=SLAB_W;
 const cut=(a,b)=>{const w=b[2]>0?SLAB_W:-SLAB_W,t=(w-a[2])/(b[2]-a[2]);return[a[0]+t*(b[0]-a[0]),a[1]+t*(b[1]-a[1])]};
 const line=(a,b)=>{g.beginPath();g.moveTo(a[0],a[1]);g.lineTo(b[0],b[1]);g.stroke()};
 g.lineCap='round';
 // grey: the other atoms' bonds inside the slab, cut at its faces
 const own=[];g.strokeStyle='rgba(135,138,145,.6)';g.lineWidth=1.3*dpr;g.beginPath();
 for(let t=0;t<B.length;t+=2){const i=B[t],j=B[t+1];
  if(mine.has(i)&&mine.has(j)){own.push([at(i),at(j),colour(A.al[i]?i:j)]);continue}
  if(!near(i)&&!near(j))continue;
  let a=at(i),b=at(j);const ia=inSlab(a),ib=inSlab(b);if(!(ia||ib)||!(inSq(a)||inSq(b)))continue;
  if(!ia)a=cut(b,a);if(!ib)b=cut(a,b);g.moveTo(a[0],a[1]);g.lineTo(b[0],b[1])}
 g.stroke();
 // the changed bond's residues, back to front, each bond in its conformer's colour (as in the viewer)
 own.sort((x,y)=>(x[0][2]+x[1][2])-(y[0][2]+y[1][2]));
 for(const[a,b,c]of own){g.strokeStyle='rgba(0,0,0,.7)';g.lineWidth=3.6*dpr;line(a,b);g.strokeStyle=c;g.lineWidth=2.2*dpr;line(a,b)}
 // red, on top: the bad connections drawn (as the filter has them) whose ends are drawn here
 g.strokeStyle=D.bad_color;g.lineWidth=4.5*dpr;
 for(const q of PL){const ok=t=>p.res.includes(q.res[t]);
  for(const e of badOf(q)){const a=pr(e.seg[0]),b=pr(e.seg[1]);
   if(q===p||((ok(0)||inSlab(a))&&(ok(1)||inSlab(b))&&(inSq(a)||inSq(b))))line(a,b)}}
}
let drawToken=0;
function drawCards(){
 if($('#cards').hidden)return;
 const tok=++drawToken,cards=[...$('#cards').children];let n=0;
 const step=()=>{if(tok!==drawToken)return;const t0=performance.now();
  while(n<cards.length&&performance.now()-t0<30){const c=cards[n++],i=rows[+c.dataset.k];
   if(!FR.has(i))FR.set(i,frame(PL[i]));cartoon(c.querySelector('canvas'),PL[i],FR.get(i))}
  if(n<cards.length)requestAnimationFrame(step)};
 step();
}

let pending=false;
function place(){
 const dir=new THREE.Vector3(0,0,1).applyQuaternion(view.quat),slab=+$('#slab').value;
 cam.position.copy(view.target).addScaledVector(dir,view.dist);cam.quaternion.copy(view.quat);
 cam.near=Math.max(0.5,view.dist-slab);cam.far=view.dist+slab;cam.updateProjectionMatrix();
 scene.fog.near=view.dist-slab*0.2;scene.fog.far=view.dist+slab;
 light.position.copy(cam.position).add(new THREE.Vector3(0,1,0).applyQuaternion(view.quat).multiplyScalar(view.dist*0.5));
 dirty();
}
function dirty(){if(!pending){pending=true;requestAnimationFrame(draw)}}
function draw(){
 pending=false;const w=stage.clientWidth,h=stage.clientHeight;
 if(renderer.domElement.width!==Math.round(w*renderer.getPixelRatio())||renderer.domElement.height!==Math.round(h*renderer.getPixelRatio())){renderer.setSize(w,h,false);cam.aspect=w/h;cam.updateProjectionMatrix()}
 renderer.render(scene,cam);
}
new ResizeObserver(()=>dirty()).observe(stage);

/* controls: rotate, pan, zoom, click to centre */
const ptrs=new Map();let drag=null;
stage.addEventListener('contextmenu',e=>e.preventDefault());
stage.addEventListener('pointerdown',e=>{
 stage.setPointerCapture(e.pointerId);ptrs.set(e.pointerId,[e.clientX,e.clientY]);
 drag={mode:e.button===2||e.shiftKey?'pan':'rot',x:e.clientX,y:e.clientY,x0:e.clientX,y0:e.clientY,t:performance.now()};
 if(ptrs.size===2)drag.mode='pinch',drag.d=pd();
});
const pd=()=>{const[a,b]=[...ptrs.values()];return Math.hypot(a[0]-b[0],a[1]-b[1])};
stage.addEventListener('pointermove',e=>{
 if(!drag)return;ptrs.set(e.pointerId,[e.clientX,e.clientY]);
 const dx=e.clientX-drag.x,dy=e.clientY-drag.y;drag.x=e.clientX;drag.y=e.clientY;
 const rect=stage.getBoundingClientRect();
 if(drag.mode==='pinch'&&ptrs.size===2){const d=pd();view.dist=Math.min(600,Math.max(4,view.dist*drag.d/d));drag.d=d;place();return}
 if(drag.mode==='rot'){view.quat.multiply(tmpQ.setFromAxisAngle(new THREE.Vector3(0,1,0),-dx*0.008));view.quat.multiply(tmpQ.setFromAxisAngle(new THREE.Vector3(1,0,0),-dy*0.008));view.quat.normalize();place()}
 else if(drag.mode==='pan'){const k=2*view.dist*Math.tan(Math.PI*cam.fov/360)/rect.height;
  view.target.addScaledVector(new THREE.Vector3(1,0,0).applyQuaternion(view.quat),-dx*k).addScaledVector(new THREE.Vector3(0,1,0).applyQuaternion(view.quat),dy*k);place()}
});
const up=e=>{ptrs.delete(e.pointerId);if(!drag)return;
 const moved=Math.hypot(e.clientX-drag.x0,e.clientY-drag.y0);
 if(drag.mode==='rot'&&moved<5&&performance.now()-drag.t<500)pick(e);
 drag=ptrs.size?drag:null};
stage.addEventListener('pointerup',up);stage.addEventListener('pointercancel',up);
stage.addEventListener('wheel',e=>{e.preventDefault();view.dist=Math.min(600,Math.max(4,view.dist*Math.exp(e.deltaY*0.0012)));place()},{passive:false});
function pick(e){
 const rect=stage.getBoundingClientRect(),x=e.clientX-rect.left,y=e.clientY-rect.top,v=new THREE.Vector3();let best=-1,bd=14*14,bz=1e9;
 for(let i=0;i<N;i++){v.set(P[3*i],P[3*i+1],P[3*i+2]).project(cam);if(v.z<-1||v.z>1)continue;
  const sx=(v.x+1)/2*rect.width,sy=(1-v.y)/2*rect.height,d=(sx-x)**2+(sy-y)**2;
  if(d<bd-20||(d<bd+20&&v.z<bz)){bd=d;bz=v.z;best=i}}
 if(best<0)return;
 info(`${A.rn[best][0]+A.rn[best].slice(1).toLowerCase()}${A.rs[best]} ${A.nm[best]}${A.al[best]?', altloc '+A.al[best]:''}`);
 fly(V(P,3*best));
}
function info(t){$('#info').textContent=t}
function fly(to,dist){
 const a=view.target.clone(),da=view.dist,t0=performance.now(),T=reduce?0:350;
 const step=()=>{const u=T?Math.min(1,(performance.now()-t0)/T):1,s=u*u*(3-2*u);
  view.target.lerpVectors(a,to,s);if(dist)view.dist=da+(dist-da)*s;place();if(u<1)requestAnimationFrame(step)};
 step();
}
function go(k){
 cur=k;document.querySelectorAll('.on').forEach(t=>t.classList.remove('on'));
 document.querySelectorAll(`[data-k="${k}"]`).forEach(t=>{t.classList.add('on');t.scrollIntoView({block:'nearest'})});
 const p=PL[rows[k]],bad=badOf(p),ref=refOf(p),pts=[...bad,...ref].flatMap(e=>e.seg),c=new THREE.Vector3();
 pts.forEach(q=>c.add(V(q)));c.multiplyScalar(1/pts.length);
 $('#slab').value=10;$('#slab').dispatchEvent(new Event('input'));
 fly(c,30);
 info(`#${k+1} ${p.bm} · bad connections ${bad.map(e=>e.c).join('')} · reference connections ${ref.map(e=>e.p).join(' ')||'-'} · max angle ${Math.max(...bad.map(e=>e.a)).toFixed(1)}° · min match ${Math.min(...bad.map(e=>e.m)).toFixed(2)} Å · bond Z ${p.z.replace('->','→')}`);
}
function whole(){
 const c=new THREE.Vector3();for(let i=0;i<N;i++)c.add(V(P,3*i));c.multiplyScalar(1/N);
 let r=0;for(let i=0;i<N;i++)r=Math.max(r,c.distanceTo(V(P,3*i)));
 $('#slab').value=Math.min(+$('#slab').max,r+4);$('#slab').dispatchEvent(new Event('input'));
 cur=null;document.querySelectorAll('.on').forEach(t=>t.classList.remove('on'));
 view.quat.identity();fly(c,r*3.6);info('');
}
for(const id of ['#rows','#cards'])$(id).addEventListener('click',e=>{const t=e.target.closest('[data-k]');if(t)go(+t.dataset.k)});
$('#reset').addEventListener('click',whole);
const step=d=>{if(rows.length)go(cur===null?(d>0?0:rows.length-1):(cur+d+rows.length)%rows.length)};
$('#prev').addEventListener('click',()=>step(-1));$('#next').addEventListener('click',()=>step(1));
addEventListener('keydown',e=>{if(e.key==='['||e.key===']')step(e.key===']'?1:-1)});
setView();buildPlaces();showLayers();whole();
}
</script>
</body>
</html>
"""


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("model", help="the model given to compare_connectivity.py")
    parser.add_argument("reference", help="the reference given to compare_connectivity.py")
    parser.add_argument("--out-dir", help="the --out-dir given to compare_connectivity.py, if any")
    parser.add_argument("--artifact", action="store_true",
                        help="for publishing as a claude.ai artifact: add a search description, write connectivity_artifact.html")
    args = parser.parse_args()
    write_webpage(args.model, args.reference, args.out_dir, args.artifact)
