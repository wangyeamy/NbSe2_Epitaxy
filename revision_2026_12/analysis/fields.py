"""Reduce periodic QE scalar CUBEs. Coordinates are bohr in the source files."""
import argparse
import csv
import json
from pathlib import Path
import re
import numpy as np

from qe_sites import BOHR_A, RY_EV, NUMBER, scf_geometry


class Cube:
    def __init__(self, path):
        with Path(path).open('rb',buffering=0) as f:
            header=[f.readline().decode('ascii',errors='replace') for _ in range(6)]
            atomline=header[2].split()
            self.origin=np.array(atomline[1:4],float)
            nat=int(atomline[0])
            if nat<=0: raise ValueError('Expected single real scalar with atom list')
            dim=[row.split() for row in header[3:]]
            self.shape=tuple(int(row[0]) for row in dim)
            if min(self.shape)<=0: raise ValueError('Expected QE CUBE grid in bohr')
            self.steps=np.array([row[1:4] for row in dim],float)
            sites=[f.readline().decode('ascii') for _ in range(nat)]
            self.atoms=np.array([row.split() for row in sites],float)
            self.header=header+sites
            self.values=np.fromfile(f,dtype=float,sep=' ').reshape(self.shape)
        if not np.all(np.isfinite(self.values)): raise ValueError('Invalid field')
        if not np.allclose(self.steps[:2,2],0) or not np.allclose(self.steps[2,:2],0) or self.steps[2,2]<=0:
            raise ValueError('Expected slab normal parallel to +z')
        self.z=(self.origin[2]+np.arange(self.shape[2])*self.steps[2,2])*BOHR_A
        self.cell=np.array(self.shape)[:,None]*self.steps
        self.area=np.linalg.norm(np.cross(*self.cell[:2]))*BOHR_A**2
        self.dz=self.steps[2,2]*BOHR_A

    def check_atoms(self, elements, frac, lattice):
        numbers={'Nb':41,'Se':34,'Al':13,'O':8,'B':5,'N':7}
        if not np.array_equal(self.atoms[:,0], [numbers[s] for s in elements]):
            raise ValueError('CUBE and SCF species mismatch')
        if np.max(abs(self.cell*BOHR_A-lattice))>0.001:
            raise ValueError('CUBE and SCF cell mismatch')
        df=self.atoms[:,2:5]@np.linalg.inv(self.cell)-frac
        if np.max(abs((df-np.rint(df))@lattice))>0.001:
            raise ValueError('CUBE and SCF geometry mismatch')


def signed_surfaces(grid,delta,level,out):
    from skimage.measure import marching_cubes
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    fig=plt.figure(figsize=(7,6))
    ax=fig.add_subplot(projection='3d')
    for sign,color in [(1,'#ce4934'),(-1,'#186598')]:
        verts,faces,_,_=marching_cubes((sign*delta).astype('f4'),level=level)
        cart=(verts@grid.steps+grid.origin)*BOHR_A
        mesh=Poly3DCollection(cart[faces],facecolor=color,edgecolor='none',alpha=.65,rasterized=True)
        ax.add_collection3d(mesh)
    points=grid.atoms[:,2:5]*BOHR_A
    ax.scatter(*points.T,s=4,color='0.3')
    for axis,v in zip('xyz',points.T):
        getattr(ax,'set_'+axis+'lim')(float(v.min())-2,float(v.max())+2)
        getattr(ax,'set_'+axis+'label')(axis+' (Å)')
    ax.set_box_aspect(np.ptp(points,axis=0)+4)
    ax.set_title(f'Electron accumulation (red) and depletion (blue)\n±{level:g} e/Å³')
    fig.tight_layout();fig.savefig(out/'signed_isosurfaces.png',dpi=300);plt.close(fig)


def density(args):
    c,u,h=[Cube(path) for path in args.cubes]
    sources=[scf_geometry(p) for p in args.scfs]
    for cube,(text,el,xyz,cell) in zip((c,u,h),sources):
        cube.check_atoms(el,xyz,cell)
        if cube.shape!=c.shape or not np.array_equal(cube.origin,c.origin) or not np.array_equal(cube.steps,c.steps):
            raise ValueError('Grid mismatch')
    if len(u.atoms)+len(h.atoms)!=len(c.atoms) or not np.allclose(np.vstack((u.atoms,h.atoms)),c.atoms,atol=.00002,rtol=0):
        raise ValueError('C must contain ordered U plus H at identical frozen positions')
    delta=c.values
    ne=[]; cube_ne=[]
    for src,grid in zip(sources,(c,u,h)):
        ne_out=float(re.search(r'number of electrons\s*=\s*('+NUMBER+')',src[0])[1])
        ne_cube=float(np.sum(grid.values)*abs(np.linalg.det(grid.steps)))
        if abs(ne_out-ne_cube)>args.charge_tolerance:
            raise ValueError(f'Density integral {ne_cube} vs SCF count {ne_out}; inspect grid and units')
        ne.append(ne_out);cube_ne.append(ne_cube)
    if abs(ne[0]-ne[1]-ne[2])>1e-6:
        raise ValueError('C/U/H electron counts inconsistent')
    delta-=u.values
    delta-=h.values
    del u,h
    avg=delta.mean(axis=(0,1))/BOHR_A**3
    dz=c.dz
    cumulative=np.r_[0., np.cumsum(avg*c.area*dz)]
    # Periodic grid sum; assign each plane's weight to [z_i,z_i+dz).
    z_edges=np.r_[c.z,c.z[-1]+dz]
    names=np.array(sources[0][1])
    atom_z=c.atoms[:,4]*BOHR_A
    top_se=atom_z[names=='Se'].max(); base_cap=atom_z[np.isin(names,['B','N'])].min()
    plane=args.partition_A if args.partition_A is not None else (top_se+base_cap)/2
    if not top_se<plane<base_cap: raise ValueError('Partition must lie in upper Se/hBN gap')
    if abs(cumulative[-1])>args.charge_tolerance: raise ValueError('C-U-H neutrality check failed')
    col=['z_A','delta_n_e_A3','cumulative_below_z_e']
    args.out.mkdir(parents=True,exist_ok=True)
    with (args.out/'planar_density.csv').open('w',newline='') as f:
        w=csv.writer(f); w.writerow(col); w.writerows(zip(c.z,avg,cumulative[:-1]))
    below=np.interp(plane,z_edges,cumulative)
    (args.out/'partition.json').write_text(json.dumps(dict(plane_A=plane,total_cell_e=cumulative[-1],electron_excess_on_cap_side_e=cumulative[-1]-below,
      sign='positive means electron accumulation',partition='integral from dividing plane to upper periodic boundary',electron_counts=ne,integrated_cube_electrons=cube_ne,individual_cube_minus_scf_e=[x-y for x,y in zip(cube_ne,ne)]),indent=2)+'\n')
    # Retain full periodic CUBE for VESTA or other signed isosurface renderers.
    with (args.out/'difference.cube').open('w') as f:
        f.write('C minus U minus isolated hBN\nElectron density difference in e/bohr^3\n')
        f.writelines(c.header[2:])
        for slab in delta:
            for line in slab:
                for i in range(0,len(line),6):
                    f.write(' '.join(f'{v:.7e}' for v in line[i:i+6])+'\n')
    if args.iso_e_A3 is not None:
        if args.iso_e_A3<=0: raise ValueError('Choose a positive isovalue')
        signed_surfaces(c,delta/BOHR_A**3,args.iso_e_A3,args.out)


def potential(args):
    cube=Cube(args.cube); raw,species,frac,cell=scf_geometry(args.scf)
    cube.check_atoms(species,frac,cell)
    ef=float(re.search(r'the Fermi energy is\s*('+NUMBER+r')\s*ev',raw,re.I)[1])
    v=cube.values.mean(axis=(0,1))*RY_EV
    args.out.mkdir(parents=True,exist_ok=True)
    np.savetxt(args.out/'planar_potential.csv',np.c_[cube.z,v],delimiter=',',header='z_A,V_electrostatic_eV',comments='')
    rows=[]
    for side,(lo,hi) in zip(('lower','upper'),(args.lower,args.upper)):
        z_atoms=cube.atoms[:,4]*BOHR_A
        if not (cube.z[0]<=lo<hi<=cube.z[-1]) or (side=='lower' and hi>=min(z_atoms)) or (side=='upper' and lo<=max(z_atoms)):
            raise ValueError(f'{side} window must be in vacuum on the labelled side')
        sel=(cube.z>=lo)&(cube.z<=hi)
        if sel.sum()<3: raise ValueError('Vacuum window too small')
        span=float(np.ptp(v[sel]))
        mean=float(np.mean(v[sel]))
        rows.append(dict(side=side,lo_A=lo,hi_A=hi,span_eV=span,slope_eV_A=np.polyfit(cube.z[sel],v[sel],1)[0],
            max_allowed_span_eV=args.max_span_eV,fermi_eV=ef,plateau_mean_eV=mean,
            work_function_eV=mean-ef if span<=args.max_span_eV else '',status='flat_window' if span<=args.max_span_eV else 'inspect_window'))
    from qe_sites import csv_write
    csv_write(args.out/'vacuum_windows.csv',rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest='mode',required=True)
    den=sub.add_parser('density')
    den.add_argument('--cubes',nargs=3,type=Path,required=True,metavar=('C','U','H'))
    den.add_argument('--scfs',nargs=3,type=Path,required=True,metavar=('C','U','H'))
    den.add_argument('--out',type=Path,required=True)
    den.add_argument('--charge-tolerance',type=float,required=True,help='Allowed absolute grid integral error in electrons')
    den.add_argument('--partition-A',type=float)
    den.add_argument('--iso-e-A3',type=float)
    pot=sub.add_parser('potential')
    pot.add_argument('cube',type=Path);pot.add_argument('scf',type=Path);pot.add_argument('out',type=Path)
    pot.add_argument('--lower',nargs=2,type=float,required=True);pot.add_argument('--upper',nargs=2,type=float,required=True)
    pot.add_argument('--max-span-eV',type=float,required=True)
    a=p.parse_args()
    if a.mode=='density': density(a)
    else: potential(a)
