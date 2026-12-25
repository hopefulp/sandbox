#!/home/joonho/anaconda3/bin/python
"""Create a standalone animated normal-mode viewer from a SIESTA Vibra directory."""

import argparse
import json
import math
import re
from pathlib import Path

ELEMENTS = (
    "X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
    "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr "
    "Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn"
).split()


def read_vibra_input(path):
    lines = path.read_text(encoding="utf-8").splitlines()
    label = None
    atoms = []
    in_block = False
    for line in lines:
        fields = line.split("#", 1)[0].split()
        if not fields:
            continue
        if fields[0].lower() == "systemlabel" and len(fields) > 1:
            label = fields[1]
        if fields[0].lower() == "%block" and len(fields) > 1:
            in_block = fields[1].lower() == "atomiccoordinatesandatomicspecies"
            continue
        if fields[0].lower() == "%endblock":
            in_block = False
            continue
        if in_block:
            if len(fields) < 5:
                raise ValueError(f"invalid atom row in {path}: {line}")
            try:
                xyz = [float(value.replace("D", "E").replace("d", "e")) for value in fields[:3]]
                species = int(fields[3])
                mass = float(fields[4].replace("D", "E").replace("d", "e"))
            except ValueError as exc:
                raise ValueError(f"invalid atom row in {path}: {line}") from exc
            atoms.append((xyz, species, mass))
    if not label:
        raise ValueError(f"SystemLabel missing from {path}")
    if not atoms:
        raise ValueError(f"AtomicCoordinatesAndAtomicSpecies missing from {path}")
    return label, atoms


def read_modes(path, natoms):
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    modes = []
    i = 0
    while i < len(lines):
        if "Eigenvector  =" not in lines[i]:
            i += 1
            continue
        try:
            mode_number = int(lines[i].split("=")[1])
            frequency = float(lines[i + 1].split("=")[1])
        except (IndexError, ValueError) as exc:
            raise ValueError(f"invalid eigenvector header in {path}, line {i + 1}") from exc
        try:
            real_start = next(j for j in range(i + 2, min(i + 6, len(lines)))
                              if "Eigenmode (real part)" in lines[j]) + 1
        except StopIteration as exc:
            raise ValueError(f"real eigenmode missing for mode {mode_number}") from exc
        vector = []
        for row in lines[real_start:]:
            if len(vector) == natoms * 3 or "Eigenmode" in row or "Eigenvector" in row:
                break
            try:
                vector.extend(float(value.replace("D", "E").replace("d", "e"))
                              for value in row.split())
            except ValueError as exc:
                raise ValueError(f"invalid eigenvector for mode {mode_number}") from exc
        if len(vector) != natoms * 3:
            raise ValueError(f"mode {mode_number} has {len(vector) // 3} atoms, expected {natoms}")
        modes.append({"number": mode_number, "frequency": frequency,
                      "vector": [vector[j:j + 3] for j in range(0, len(vector), 3)]})
        i = real_start + math.ceil(natoms / 3)
    if not modes:
        raise ValueError(f"no eigenvectors found in {path}. Run vibra first.")
    return modes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="directory containing vibra.fdf and <SystemLabel>.vectors")
    args = parser.parse_args()
    directory = args.directory.expanduser().resolve()
    if not directory.is_dir():
        parser.error(f"not a directory: {directory}")
    fdf = directory / "vibra.fdf"
    if not fdf.is_file():
        parser.error(f"vibra.fdf not found in {directory}")
    try:
        label, rows = read_vibra_input(fdf)
        vectors = directory / f"{label}.vectors"
        if not vectors.is_file():
            raise ValueError(f"{vectors.name} not found. Run vibra < vibra.fdf > vibra.out first.")
        atoms = []
        for xyz, species, mass in rows:
            if not 0 < species < len(ELEMENTS):
                raise ValueError(f"unknown atomic number {species} in {fdf}")
            atoms.append({"position": xyz, "symbol": ELEMENTS[species], "mass": mass})
        modes = read_modes(vectors, len(atoms))
    except (OSError, ValueError) as exc:
        parser.error(str(exc))

    payload = json.dumps({"label": label, "atoms": atoms, "modes": modes},
                         ensure_ascii=False, separators=(",", ":"))
    html = TEMPLATE.replace("__DATA__", payload)
    output = directory / f"{label}_modes.html"
    output.write_text(html, encoding="utf-8")
    print(f"Created {output}")


TEMPLATE = r'''<!doctype html>
<html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>__DATA_LABEL__ SIESTA normal modes</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f2f5f7;color:#173243;font:15px/1.5 system-ui,sans-serif}
main{max-width:1120px;margin:auto;padding:24px}h1{margin:0;font-size:30px}.muted{color:#637c8b}
.layout{display:grid;grid-template-columns:270px 1fr;gap:16px;margin-top:18px}
aside,article{background:#fff;border:1px solid #dce6eb;border-radius:16px;overflow:hidden}
aside{padding:15px}.mode{display:flex;justify-content:space-between;width:100%;border:0;border-radius:8px;background:white;padding:8px;cursor:pointer;text-align:left}
.mode:hover{background:#edf5f6}.mode.active{background:#dcf3ed;color:#075c50;font-weight:700}.neg{color:#b35414}
.scene{background:radial-gradient(ellipse at center,#25475b,#102639);color:white;padding:16px}
.bar{display:flex;justify-content:space-between;align-items:center}.freq{font-size:24px;font-weight:700}
canvas{display:block;width:100%;height:370px;touch-action:none;cursor:grab}
.controls{display:flex;gap:14px;align-items:center;flex-wrap:wrap;padding:14px}
button{font:inherit}#play{border:0;background:#08796f;color:white;border-radius:8px;padding:7px 13px;cursor:pointer}
input{accent-color:#08796f}#modeinfo{padding:0 15px 14px}
@media(max-width:720px){main{padding:12px}.layout{grid-template-columns:1fr}canvas{height:290px}}
</style>
<main><h1 id="heading"></h1><div class="muted" id="sub"></div>
<div class="layout"><aside><b>Normal modes</b><div id="list"></div></aside>
<article><div class="scene"><div class="bar"><b id="name"></b><span class="freq" id="freq"></span></div>
<canvas id="view" aria-label="Animated molecular normal mode"></canvas><div class="muted" style="color:#b9d1db">Drag to rotate · arrows show displacement direction</div></div>
<div class="controls"><button id="play">Pause</button><label>Amplitude <input id="amp" type="range" min="0" max="0.8" step="0.01" value="0.22"><span id="ampval"></span></label>
<label><input id="arrows" type="checkbox" checked> arrows</label></div><div id="modeinfo"></div></article></div></main>
<script>
const D=__DATA__,E=document.getElementById.bind(document),canvas=E('view'),ctx=canvas.getContext('2d');
E('heading').textContent=D.label+' normal modes';E('sub').textContent=D.atoms.length+' atoms · '+D.modes.length+' modes · Γ';
const list=E('list'),buttons=[],names=D.atoms.map(a=>a.symbol),colors={H:'#dbeaf4',C:'#626e78',N:'#5288d4',O:'#e55048',S:'#e6bd45',P:'#e38b3b'};
let selected=0,phase=0,playing=true,last=0,yaw=.55,pitch=.28,disp=[];
const fmt=x=>Math.abs(x)<1e-5?x.toFixed(6):x.toFixed(2);
function choose(i){selected=i;phase=0;const m=D.modes[i];E('name').textContent='Mode '+String(m.number).padStart(2,'0');E('freq').textContent=fmt(m.frequency)+' cm⁻¹';
E('modeinfo').textContent=m.frequency<0?'Imaginary frequency. Animation shows the displacement direction.':'Displacement vectors are mass weighted and scaled for visibility.';
disp=m.vector.map((v,j)=>v.map(x=>x/Math.sqrt(D.atoms[j].mass)));let max=Math.max(...disp.map(v=>Math.hypot(...v)));disp=disp.map(v=>v.map(x=>x/max));
buttons.forEach((b,j)=>b.classList.toggle('active',i===j));}
D.modes.forEach((m,i)=>{let b=document.createElement('button');b.className='mode';b.innerHTML='<span>'+String(m.number).padStart(2,'0')+'</span><span class="'+(m.frequency<0?'neg':'')+'">'+fmt(m.frequency)+'</span>';b.onclick=()=>choose(i);list.appendChild(b);buttons.push(b)});
function rotate(p){let c=Math.cos(yaw),s=Math.sin(yaw),a=Math.cos(pitch),b=Math.sin(pitch);let x=c*p[0]+s*p[2],z=-s*p[0]+c*p[2];return [x,a*p[1]-b*z,b*p[1]+a*z]}
function draw(){let w=canvas.clientWidth,h=canvas.clientHeight,d=devicePixelRatio||1;if(canvas.width!==w*d||canvas.height!==h*d){canvas.width=w*d;canvas.height=h*d}ctx.setTransform(d,0,0,d,0,0);ctx.clearRect(0,0,w,h);
let amp=+E('amp').value,coords=D.atoms.map((a,i)=>a.position.map((x,k)=>x+amp*disp[i][k]*Math.sin(phase))),span=Math.max(...[0,1,2].map(k=>Math.max(...coords.map(p=>p[k]))-Math.min(...coords.map(p=>p[k]))),1),scale=Math.min(w,h)*.58/span;
let pts=coords.map(p=>{let q=rotate(p);return [w/2+q[0]*scale,h/2-q[1]*scale,q[2]]});
for(let i=1;i<pts.length;i++){ctx.beginPath();ctx.moveTo(pts[0][0],pts[0][1]);ctx.lineTo(pts[i][0],pts[i][1]);ctx.strokeStyle='#a8c1ce';ctx.lineWidth=7;ctx.stroke()}
pts.map((p,i)=>i).sort((a,b)=>pts[a][2]-pts[b][2]).forEach(i=>{let [x,y]=pts[i],r=Math.max(9,Math.min(25,scale*(D.atoms[i].symbol==='H'?.15:.23)));let g=ctx.createRadialGradient(x-r*.35,y-r*.4,1,x,y,r);g.addColorStop(0,'#fff');g.addColorStop(.35,colors[D.atoms[i].symbol]||'#76a5c2');g.addColorStop(1,'#263f50');ctx.fillStyle=g;ctx.beginPath();ctx.arc(x,y,r,0,7);ctx.fill();ctx.fillStyle='#183344';ctx.font='bold 11px sans-serif';ctx.textAlign='center';ctx.fillText(D.atoms[i].symbol,x,y+4)});
if(E('arrows').checked)disp.forEach((v,i)=>{let q=rotate(v),x=pts[i][0],y=pts[i][1],ex=x+q[0]*scale*.34,ey=y-q[1]*scale*.34;ctx.strokeStyle='#69f2cc';ctx.lineWidth=2.5;ctx.beginPath();ctx.moveTo(x,y);ctx.lineTo(ex,ey);ctx.lineTo(ex-q[0]*8+q[1]*4,ey+q[1]*8+q[0]*4);ctx.moveTo(ex,ey);ctx.lineTo(ex-q[0]*8-q[1]*4,ey+q[1]*8-q[0]*4);ctx.stroke()})}
function frame(t){if(playing)phase+=(t-last)*.004;last=t;draw();requestAnimationFrame(frame)}
E('play').onclick=()=>{playing=!playing;E('play').textContent=playing?'Pause':'Play'};E('amp').oninput=()=>E('ampval').textContent=(+E('amp').value).toFixed(2);E('amp').oninput();
let drag=false,prev;canvas.onpointerdown=e=>{drag=true;prev=[e.clientX,e.clientY];canvas.setPointerCapture(e.pointerId)};canvas.onpointermove=e=>{if(drag){yaw+=(e.clientX-prev[0])*.01;pitch+=(e.clientY-prev[1])*.01;prev=[e.clientX,e.clientY]}};canvas.onpointerup=()=>drag=false;
document.onkeydown=e=>{if(e.target.tagName==='INPUT')return;if(e.key==='ArrowDown'||e.key==='ArrowUp'){e.preventDefault();choose((selected+(e.key==='ArrowDown'?1:D.modes.length-1))%D.modes.length)}};
choose(0);requestAnimationFrame(frame);
</script></html>'''.replace("__DATA_LABEL__", "")


if __name__ == "__main__":
    main()
