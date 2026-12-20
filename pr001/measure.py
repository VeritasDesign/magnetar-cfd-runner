"""Recover patch pressure and signed flow from native icoFoam fields."""
import json, re, sys
from pathlib import Path
import numpy as np
root=Path("case")
mesh=root/"constant/polyMesh"
def payload(path):
    return path.read_text().split("}",1)[1]
def items(path,pattern):
    return re.findall(pattern,payload(path),re.M)
points=np.array([np.fromstring(s,sep=" ") for s in items(mesh/"points",r"^\(([-+.\deE ]+)\)\s*$")])
faces=[list(map(int,s.split())) for s in items(mesh/"faces",r"^\d+\(([\d ]+)\)\s*$")]
owners=np.fromstring(payload(mesh/"owner").split("(",1)[1].split(")",1)[0],sep=" ",dtype=int)
def field(path):
    text=payload(path).split("internalField")[1].split("boundaryField")[0]
    group=text[text.index("(")+1:text.rindex(")")]
    return np.fromstring(group.replace("("," ").replace(")"," "),sep=" ")
src="inlet" if sys.argv[1]=="forward" else "outlet"
dst="outlet" if src=="inlet" else "inlet"
def port(name):
    info=re.search(r"\b"+name+r"\s*\{([^}]+)",(mesh/"boundary").read_text())[1]
    first=int(re.search(r"startFace\s+(\d+)",info)[1])
    n=int(re.search(r"nFaces\s+(\d+)",info)[1])
    ids=np.arange(first,first+n)
    vectors=[]
    for i in ids:
        poly=points[faces[i]]
        vectors.append(np.cross(poly,np.roll(poly,-1,axis=0)).sum(axis=0)/2)
    return owners[ids],np.array(vectors)
source,sa=port(src)
sink,da=port(dst)
q=json.loads(Path("receipt/source.json").read_text())["flow"]
out=[]
for t in sorted((x for x in root.iterdir() if x.name.replace(".","").isdigit() and float(x.name)>0),key=lambda x:float(x.name)):
    pressure=field(t/"p")
    velocity=field(t/"U").reshape((-1,3))
    dp=998*np.average(pressure[source],weights=np.linalg.norm(sa,axis=1))
    flux=np.sum(velocity[sink]*da)
    out.append(dict(time=float(t.name),dp_Pa=dp,outflow_m3_s=flux,relative_flow_error=(flux-q)/q))
assert len(out)>=4
Path("receipt/samples.json").write_text(json.dumps(out))
print("FINAL_SAMPLES",json.dumps(out[-4:]))
