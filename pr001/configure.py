"""Measure the supplied planar valve mesh and configure a matched-flow case."""
import json, re, sys
from pathlib import Path
from shapely.geometry import LineString
from shapely.ops import unary_union
root=Path("case")
mesh=root/"constant/polyMesh"
def rows(name, expression):
    return re.findall(expression,(mesh/name).read_text(),re.M)
points=[tuple(map(float,s.split())) for s in rows("points",r"^\(([-+.\deE ]+)\)\s*$")]
faces=[list(map(int,s.split())) for s in rows("faces",r"^\d+\(([\d ]+)\)\s*$")]
boundary=(mesh/"boundary").read_text()
def patch(name):
    body=re.search(r"\b"+name+r"\s*\{([^}]+)",boundary).group(1)
    start=int(re.search(r"startFace\s+(\d+)",body)[1])
    size=int(re.search(r"nFaces\s+(\d+)",body)[1])
    return faces[start:start+size]
z=max(p[2] for p in points)
depth=z-min(p[2] for p in points)
lines={}
for name in ("inlet","outlet","wall"):
    lines[name]=[ [points[k][:2] for k in f if abs(points[k][2]-z)<1e-8] for f in patch(name)]
    assert all(len(seg)==2 for seg in lines[name])
area=0
for face in patch("frontAndBack"):
    if all(abs(points[k][2]-z)<1e-8 for k in face):
        ring=[points[k] for k in face]
        area+=abs(sum(a[0]*b[1]-a[1]*b[0] for a,b in zip(ring,ring[1:]+ring[:1])))/2
base=Path("outline.json")
if not base.exists():
    base.write_text(json.dumps(lines))
else:
    original=json.loads(base.read_text())
    for name,segments in lines.items():
        a,b=[unary_union([LineString(s) for s in group]) for group in (segments,original[name])]
        assert a.hausdorff_distance(b)<1e-7 and abs(a.length-b.length)<1e-6, name
length=max(p[0] for p in points)-min(p[0] for p in points)
wall=sum(LineString(s).length for s in lines["wall"])
diameter=4*area*depth/(2*area+wall*depth)
flow=500*(0.001002/998)/diameter*(area/length)*depth
print(json.dumps(dict(area=area,length=length,depth=depth,diameter=diameter,flow=flow)),flush=True)
port="inlet" if sys.argv[1]=="forward" else "outlet"
sink="outlet" if port=="inlet" else "inlet"
speed=flow/(sum(LineString(s).length for s in lines[port])*depth)
def dictionary(path,body):
    path=root/path
    header=path.read_text().split("FoamFile")[1].split("}",1)[0]
    path.write_text("FoamFile"+header+"}\n"+body+"\n")
dictionary("0/U",f"dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0); boundaryField {{ {port} {{ type fixedValue; value uniform ({-speed if port=='inlet' else speed} 0 0); }} {sink} {{ type zeroGradient; }} wall {{ type noSlip; }} frontAndBack {{ type empty; }} }}")
dictionary("0/p",f"dimensions [0 2 -2 0 0 0 0]; internalField uniform 0; boundaryField {{ {port} {{ type zeroGradient; }} {sink} {{ type fixedValue; value uniform 0; }} wall {{ type zeroGradient; }} frontAndBack {{ type empty; }} }}")
dictionary("constant/transportProperties","nu [0 2 -1 0 0 0 0] 1.004008016e-6;")
func=""
for name in ("inlet","outlet"):
    for field,op in (("p","areaAverage"),("phi","sum")):
        func+=f"{name}_{field} {{ type surfaceFieldValue; libs (fieldFunctionObjects); writeControl timeStep; writeInterval 100; regionType patch; name {name}; operation {op}; fields ({field}); writeFields false; }}"
dictionary("system/controlDict",f"application icoFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 40; deltaT {sys.argv[2]}; writeControl runTime; writeInterval 40; writeFormat ascii; writePrecision 12; timeFormat general; timePrecision 8; runTimeModifiable false; functions {{ {func} }}")
