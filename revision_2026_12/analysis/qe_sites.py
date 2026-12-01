"""Fixed-geometry QE output, site groups, and per-atom D3 forces."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re

import numpy as np

RY_EV = 13.605693122994
BOHR_A = 0.529177210903
FORCE = RY_EV / BOHR_A
NUMBER = r'[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][-+]?\d+)?'


def floats(s):
    return [float(x.replace('D', 'E').replace('d', 'e')) for x in re.findall(NUMBER, s)]


def csv_write(path, rows):
    if not rows:
        raise ValueError(f'No rows for {path}')
    with Path(path).open('w', newline='', encoding='utf-8') as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def scf_geometry(path):
    text = Path(path).read_text(encoding='utf-8', errors='replace')
    if (text.count('Program PWSCF') != 1 or text.count('convergence has been achieved') != 1 or
        'convergence NOT achieved' in text or 'JOB DONE.' not in text or 'End of BFGS' in text):
        raise ValueError(f'Expected a single converged fixed-geometry SCF: {path}')
    n = int(re.search(r'number of atoms/cell\s*=\s*(\d+)', text)[1])
    coords = re.findall(r'^\s*(\d+)\s+(\w+)\s+tau\(\s*\d+\s*\)\s*=\s*\(\s*([^)]*)', text.split('positions (cryst. coord.)', 1)[1], re.M)
    if [int(r[0]) for r in coords] != list(range(1,n+1)):
        raise ValueError('Incomplete or ambiguous coordinates')
    species = [r[1] for r in coords]
    xyz = np.array([floats(r[2]) for r in coords])
    axes = re.findall(r'^\s*a\([123]\)\s*=\s*\(\s*([^)]*)', text, re.M)
    alat = float(re.search(r'celldm\(1\)=\s*('+NUMBER+')', text)[1])
    cell = np.array([floats(s) for s in axes])*alat*BOHR_A
    if cell.shape != (3,3) or not np.allclose(cell[:2,2],0):
        raise ValueError('Expected one slab cell with in-plane lattice vectors')
    return text, species, xyz, cell


def layers(species, z):
    types = np.array(species)
    groups = list(species)
    if 'Se' in species:
        ni = np.flatnonzero(types=='Nb')
        si = np.flatnonzero(types=='Se')
        if len(ni)!=16 or len(si)!=32:
            raise ValueError('Unexpected NbSe2 layer size')
        for i in si:
            groups[i] = 'Se_top' if z[i]>max(z[ni]) else 'Se_bottom' if z[i]<min(z[ni]) else ''
        if groups.count('Se_top')!=16 or groups.count('Se_bottom')!=16:
            raise ValueError('Se planes poorly separated or cross a cell boundary')
    return groups


def forceblock(text, title, n):
    if text.count(title)!=1:
        raise ValueError(f'Missing or multiple force blocks: {title}')
    block='\n'.join(text.split(title)[1].strip().splitlines()[:n])
    rows=re.findall(r'^\s*atom\s+(\d+)\s+type\s+\d+\s+force\s*=\s*(.*)$',block,re.M)
    if [int(i) for i,_ in rows]!=list(range(1,n+1)):
        raise ValueError(f'Incomplete {title}')
    data=np.array([floats(s) for _,s in rows])
    if data.shape!=(n,3) or not np.isfinite(data).all():
        raise ValueError(f'Invalid vectors in {title}')
    return data*FORCE


def paired_d3(c, u, out):
    inputs=[scf_geometry(f) for f in (c,u)]
    ct,cs,cxyz,cell=inputs[0]
    ut,us,uxyz,ucell=inputs[1]
    n=len(us)
    for keyword in ('kinetic-energy cutoff','charge density cutoff','number of k points'):
        pattern=r'^\s*'+re.escape(keyword)+r'\s*=\s*(.+)$'
        read=lambda txt: [m.strip() for m in re.findall(pattern,txt,re.M)]
        if not read(ct) or read(ct)!=read(ut):
            raise ValueError(f'C/U settings mismatch: {keyword}')
    def xc_indices(text):
        labels=re.findall(r'Exchange-correlation[^\n]+\n\s*\(\s*([\d\s]+)\)',text)
        return {tuple(v.split()) for v in labels}
    if len(xc_indices(ct))!=1 or xc_indices(ct)!=xc_indices(ut):
        raise ValueError('C/U exchange-correlation functional indices differ')
    pp=r'PseudoPot\.\s*#\s*\d+\s+for\s+(\w+)\s+read from file:\s*\n[^\n]+\n\s*MD5 check sum:\s*([0-9a-fA-F]{32})'
    cp,up=[dict(re.findall(pp,t)) for t in (ct,ut)]
    if set(us)!=set(up) or any(cp.get(s)!=up[s] for s in set(us)):
        raise ValueError('Missing or mismatched shared pseudopotential hashes')
    displacement=cxyz[:n]-uxyz
    displacement-=np.rint(displacement)
    if (cs[:n]!=us or set(cs[n:])!={'B','N'} or not np.allclose(cell,ucell,atol=1e-7)
        or np.max(abs(displacement@cell))>1e-5):
        raise ValueError('C and U do not match in species, cell, or shared atom coordinates')
    groups=np.array(layers(us,(uxyz@cell)[:,2]))
    result={}
    for term,title in [('total','Forces acting on atoms (cartesian axes, Ry/au):'),('D3','DFT-D3 dispersion contribution to forces:')]:
        result[term]=forceblock(ct,title,len(cs))[:n] - forceblock(ut,title,n)
    result['remainder']=result['total']-result['D3']
    atoms=[]
    planes=[]
    for term,d in result.items():
        for i,(x,y,z) in enumerate(d):
            atoms.append(dict(term=term,atom_index=i+1,plane_or_element=groups[i],delta_Fx_eV_A=x,delta_Fy_eV_A=y,delta_Fz_eV_A=z))
        for plane in ('Nb','Se_top','Se_bottom'):
            values=d[groups==plane,2]
            planes.append(dict(term=term,plane=plane,n_atoms=len(values),mean_delta_Fz_eV_A=np.mean(values),sum_delta_Fz_eV_A=np.sum(values)))
    out.mkdir(parents=True,exist_ok=True)
    csv_write(out/'d3_atoms.csv',atoms)
    csv_write(out/'d3_planes.csv',planes)
    (out/'d3_sources.json').write_text(json.dumps({k:{'file':v.name,'sha256':hashlib.sha256(v.read_bytes()).hexdigest()} for k,v in [('C',c),('U',u)]},indent=2)+'\n')
    return planes


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('c',type=Path); p.add_argument('u',type=Path); p.add_argument('out',type=Path)
    a=p.parse_args()
    for row in paired_d3(a.c,a.u,a.out):
        print(row['term'],row['plane'],round(float(row['mean_delta_Fz_eV_A']),6))
