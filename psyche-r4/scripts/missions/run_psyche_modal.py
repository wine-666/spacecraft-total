"""Free-free rigid hub / flexible deployed wings, plus separate fixed-root checks."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import sys

import numpy as np
import yaml

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from spacecraft_design.engineering.structural_fem import StructuralFemEvaluator
from scripts.missions.psyche_overall_integration import support_centers_mm
from scripts.missions.psyche_solar_wing import PANEL_THICKNESS_MM, ROOT_GAP_MM, wing_hardware

TASK = ROOT/'tasks/psyche_sampling_concept'
OUT = TASK/'mechanics_R4'
CONFIG = TASK/'modal_screen.yaml'


def read(path):
    return path.read_text(encoding='utf-8-sig')


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def table(path, data):
    with path.open('w', encoding='utf-8-sig', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(data[0]))
        writer.writeheader()
        writer.writerows(data)


def write(path, data):
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False)+'\n', encoding='utf-8')


def ledger(b, candidate, phase,geometry=None):
    """Equivalent rigid hub in SI. Each allocation is counted exactly once."""
    data = b['inputs']
    p, sample, ret = data['platform'], data['sampling_interface'], data['sample_return']
    alloc = p['dry_mass_allocations_kg']
    eq = data['overall_integration']['internal_equipment']
    wing_mass = b['solar_wing_detail']['structure']['wing_mass_kg']
    xe = candidate['departure']['xenon_loaded_kg'] if phase != 'handoff' else candidate['xe_total_at_handoff_kg']
    groups = []

    def add(name, mass, center, size=None, tensor=None):
        c = np.array(center)/1000
        if tensor is None:
            dim2 = (np.array(size or [0, 0, 0])/1000)**2
            tensor = np.diag(mass*(dim2.sum()-dim2)/12)
        groups.append((name, mass, c, np.array(tensor)))

    for name, item in eq.items():
        mass = alloc[name]
        if name == 'power_and_storage':
            mass -= 2*wing_mass
        if name == 'telecommunications':
            mass -= ret['external_antenna_mass_kg']
        add(name, mass, item['center_mm'], item['size_mm'])
    remainder=alloc['structure_and_interfaces']
    if phase=='integrated':
        for row in geometry['structural_masses']:
            add(row['name'],row['kg'],row['center_mm'],tensor=row['inertia_kg_m2'])
            remainder-=row['kg']
        check(abs(remainder-geometry['remainder_excluding_fasteners_kg'])<1e-5,'structure budget')
    add('primary_structure', remainder, [0]*3, p['bus_size_mm'])
    add('growth', alloc['mass_growth_allowance'], [0]*3)
    add('S2', sample['package_mass_kg'], sample['stowed_cg_bus_mm'],
        tensor=b['sampling_s2']['dry_local_inertia_kg_m2'])
    add('transfer', alloc['sample_transfer'], data['overall_integration']['s2']['transfer_cg_mm'])
    add('Xe', xe, b['cruise_tank']['center_mm'], b['cruise_tank']['outer_envelope_mm'])
    add('chemical', data['transfer']['near_surface_propellant_allocation_kg'],
        eq['near_surface_propulsion_and_tank']['center_mm'], eq['near_surface_propulsion_and_tank']['size_mm'])
    for name, center in support_centers_mm(p['bus_size_mm'], 200).items():
        add(name, alloc['support_and_fixation']/4, center)
    add('antenna', ret['external_antenna_mass_kg'], [0, ret['antenna_y_mm'], p['bus_size_mm'][2]/2+190],
        [2000, 2000, 380])
    add('return_mount', ret['mount_mass_kg'], b['sample_return']['mount_center_mm'],
        ret['vehicle_size_mm'][:2]+[ret['mount_height_mm']])
    add('return_loaded_no_sample', b['sample_return']['vehicle_mass_carried_outbound_kg'],
        b['sample_return']['vehicle_center_mm'], ret['vehicle_size_mm'])
    hub = sum(m for _,m,_,_ in groups)
    cg = sum(m*c for _,m,c,_ in groups)/hub
    eye = np.eye(3)
    inertia = sum(J+m*(np.dot(c-cg,c-cg)*eye-np.outer(c-cg,c-cg)) for _,m,c,J in groups)
    # Six positive cubature masses reproduce hub mass, centroid and all six inertia terms.
    covariance = (np.trace(inertia)*eye/2-inertia)/hub
    values, axes = np.linalg.eigh(covariance)
    check(values.min()>0, 'hub inertia')
    pts = [(hub/6, cg+sign*axes[:,k]*math.sqrt(3*values[k])) for k in range(3) for sign in (-1,1)]
    reassembled = sum(m*((x-cg)@(x-cg)*eye-np.outer(x-cg,x-cg)) for m,x in pts)
    check(np.allclose(inertia,reassembled,atol=1e-8), 'inertia condensation')
    total = hub + 2*wing_mass
    expected = candidate['separation' if phase != 'handoff' else 'handoff_before_capture']
    total_cg = 1000*cg*hub/total
    check(abs(total-expected['mass_kg'])<1e-6 and (phase=='integrated' or np.linalg.norm(total_cg-expected['cg_mm'])<1e-5),
          'mass or centroid does not match R4')
    return pts, dict(hub_kg=hub, hub_cg_m=cg.tolist(), hub_inertia_kg_m2=inertia.tolist(),
                     total_mass_kg=total, total_cg_mm=total_cg.tolist(),
                     components=[dict(name=n, kg=m, center_m=c.tolist(), inertia_kg_m2=j.tolist())
                                 for n,m,c,j in groups])


def setup():
    b = json.loads(read(TASK/'outputs/baseline.json'))
    c = json.loads(read(TASK/'mission_merge_v5_2/mission_candidate.json'))
    cfg = yaml.safe_load(read(CONFIG))
    p = b['inputs']['platform']
    check(b['inputs']==yaml.safe_load(read(TASK/'inputs/baseline.yaml')), 'regenerate baseline first')
    detail = p['solar_wing_detail']
    h = wing_hardware('port',-1,p['bus_size_mm'][0],b['power']['solar_wing'],detail,False)
    mat = yaml.safe_load(read(ROOT/'configs/materials.yaml'))['materials'][detail['material_id']]
    cfg.update(length=p['wing_panel_span_mm']*2/1000, width=p['wing_width_mm']/1000,
               half_bus=p['bus_size_mm'][0]/2000, gap=ROOT_GAP_MM/1000, depth=PANEL_THICKNESS_MM/1000,
               pad=h['port_root_mount_1'][0][1]/1000, pad_center=abs(h['port_root_mount_1'][1][1])/1000,
               e=mat['elastic_modulus_gpa']*1e9, rho=mat['density_kg_m3'],
               panel=detail['panel_areal_mass_kg_m2'], mech=detail['mechanism_mass_per_wing_kg'],
               acceleration=detail['deployed_transverse_acceleration_m_s2'],
               old_hz=b['solar_wing_detail']['structure']['fixed_root_first_frequency_hz'])
    check(0 < cfg['face_fraction_of_panel_mass'] < 1 and 0<cfg['inboard_redistribution']<1
          and 0<cfg['seam_ei_fraction']<=1 and cfg['width']==4*cfg['pad_center'], 'invalid study parameters')
    check(all(n>=8 and n%8==0 for n in cfg['mesh_levels']), 'mesh levels must be multiples of 8')
    check(abs(cfg['length']*cfg['width']*cfg['panel']+cfg['mech']-
              b['solar_wing_detail']['structure']['wing_mass_kg'])<1e-8,'panel mass')
    return b,c,cfg


def sections(a, bias, fraction, seam):
    # Homogeneous plate matched in bending to a symmetric two-face idealisation.
    # The remaining areal mass is inertial only, not a claimed manufacturable lay-up.
    layers={}
    for side, sign in [('IN',1),('OUT',-1)]:
        face=a['panel']*fraction*(1+sign*bias)
        t=face/(2*a['rho'])
        E=a['e']*(1-(1-2*t/a['depth'])**3)
        area_mass=a['panel']*(1-fraction)+a['mech']/(a['width']*a['length'])+face
        for suffix, scale in [('',1),('SEAM',seam)]:
            layers[side+suffix]=dict(E_pa=E*scale, rho=area_mass/a['depth'], skin_mm=t*1000,
                                      kg_m2=area_mass, EI_nm2=E*scale*a['width']*a['depth']**3/12)
    return layers


def grid(n,side,nodes,elems,root,a,pads):
    """C3D20R. Match both pad edges, section break, seam edges and panel midline."""
    depth_count=a.get('depth_elements',1)
    node={}
    L,W=a['length'],a['width']
    r0=a['half_bus']+a['gap']
    gap=a['seam_width_mm']/2000
    x=np.unique(np.r_[np.linspace(0,L/2-gap,n+1),L/2-gap/2,L/2,L/2+gap/2,
                      np.linspace(L/2+gap,L,n+1)])
    lo,hi=a['pad_center']-a['pad']/2,a['pad_center']+a['pad']/2
    y=[]
    for left,right,count in [(-W/2,-hi,n//8),(-hi,-lo,n//8),(-lo,lo,n//4),(lo,hi,n//8),(hi,W/2,n//8)]:
        y.extend(np.linspace(left,right,2*count+1)[:-1])
    y=np.array(y+[W/2])
    for i in range(len(x)):
        for j in range(len(y)):
            for k in range(2*depth_count+1):
                if i%2+j%2+k%2>1:
                    continue
                nodes.append((side*(r0+x[i]),side*y[j],(k-depth_count)*a['depth']/(2*depth_count)))
                node[i,j,k]=len(nodes)
                if i==0 and (not pads or abs(abs(y[j])-a['pad_center'])<=a['pad']/2+1e-8):
                    root.append(len(nodes))
    pts=[(0,0,0),(2,0,0),(2,2,0),(0,2,0),(0,0,2),(2,0,2),(2,2,2),(0,2,2),
         (1,0,0),(2,1,0),(1,2,0),(0,1,0),(1,0,2),(2,1,2),(1,2,2),(0,1,2),
         (0,0,1),(2,0,1),(2,2,1),(0,2,1)]
    for i in range(0,len(x)-1,2):
        group=('IN' if x[i+1]<L/2 else 'OUT')+('SEAM' if abs(x[i+1]-L/2)<gap else '')
        for j in range(0,len(y)-1,2):
            for z in range(depth_count):
                elems.append((group,[node[i+di,j+dj,2*z+k] for di,dj,k in pts]))


def deck(a,n,points,layers,pads=True):
    nodes=[]; elems=[];root=[]
    for side in ([1,-1] if points else [1]):
        grid(n,side,nodes,elems,root,a,pads)
    first=len(nodes)+1
    nodes.extend(p for m,p in points)
    L=['*HEADING','Psyche SI (N,m,kg,s) deployed plate screen','*NODE,NSET=ALLN']
    for j,p in enumerate(nodes,1):
        L.append(str(j)+','+','.join(f'{v:.12g}' for v in p))
    for group,props in layers.items():
        L+=[f'*ELEMENT,TYPE=C3D20R,ELSET=PL{group}']
        for i,(g,ids) in enumerate(elems,1):
            if group==g:
                L+=[','.join(map(str,[i]+ids[:14]))+',',','.join(map(str,ids[14:]))]
        L+=[f'*MATERIAL,NAME=MAT{group}','*ELASTIC',f"{props['E_pa']:.10g},{a['nu']}",
            '*DENSITY',f"{props['rho']:.12g}", f'*SOLID SECTION,ELSET=PL{group},MATERIAL=MAT{group}']
    for i,(m,p) in enumerate(points):
        L+=[f'*ELEMENT,TYPE=MASS,ELSET=MS{i}',f'{len(elems)+i+1},{first+i}',f'*MASS,ELSET=MS{i}',f'{m:.12g}']
    L+=['*NSET,NSET=BASE']+[str(i) for i in root+list(range(first,len(nodes)+1))]
    if points:
        L+=['*RIGID BODY,NSET=BASE']
    else:
        L+=['*BOUNDARY','BASE,1,3','*STEP','*STATIC,SOLVER=PARDISO','*DLOAD']
        L+=[f"PL{group},GRAV,{a['acceleration']},0.,0.,-1." for group in layers]
        L+=['*NODE PRINT,NSET=ALLN','U','*NODE PRINT,NSET=BASE,TOTALS=YES','RF','*NODE FILE','U','*END STEP']
    L+=['*STEP','*FREQUENCY',str(12 if points else 6),'*NODE PRINT,NSET=ALLN','U','*NODE FILE','U','*END STEP']
    return '\n'.join(L)+'\n',np.array(nodes),elems,root

def cases(a):
    base=a['face_fraction_of_panel_mass']
    seam=a['seam_ei_fraction']
    yield 'integrated',max(a['mesh_levels']),'integrated',a['inboard_redistribution'],base,seam,True
    for name, bias in [('uniform',0.),('inboard',a['inboard_redistribution'])]:
        for n in a['mesh_levels']:
            yield f'{name}_{n}',n,'departure',bias,base,seam,True
        yield f'{name}_static_prev',a['mesh_levels'][-2],'fixed',bias,base,seam,True
        yield f'{name}_two_layers',a['sensitivity_mesh'],'departure',bias,base,seam,True
        yield f'{name}_static',max(a['mesh_levels']),'fixed',bias,base,seam,True
        n=a['sensitivity_mesh']
        for suffix,phase,fraction,ratio,pads in [
            ('low','departure',.25,seam,True),('high','departure',.55,seam,True),
            ('soft','departure',base,.01,True),('locked','departure',base,1.,True),
            ('full_edge','departure',base,seam,False),
            ('handoff','handoff',base,seam,True),
            ('clamped','fixed',base,seam,True)]:
            yield f'{name}_{suffix}',n,phase,bias,fraction,ratio,pads


def solve(work,name,text,reuse):
    fem=yaml.safe_load(read(ROOT/'configs/simulation.yaml'))['backends']['structure']['fem']
    folder=work/'ccx'/name
    folder.mkdir(exist_ok=True,parents=True)
    inp=folder/(name+'.inp')
    dat=folder/(name+'.dat')
    log=folder/(name+'.log')
    if not (reuse and dat.exists() and inp.exists() and read(inp)==text and log.exists() and
            'Job finished' in read(log)):
        inp.write_text(text, encoding='ascii')
        result=StructuralFemEvaluator._run([fem['calculix_executable'],'-i',name],folder,str(folder),
                                            str(folder),fem['timeout_seconds'])
        out=result.stdout+result.stderr
        log.write_text(out,encoding='utf-8')
        check(result.returncode==0 and 'Job finished' in out and '*ERROR' not in out, f'{name}: see {log}')
    return read(dat)


def prepare(rebuild_geometry=False):
    b,c,a=setup()
    OUT.mkdir(exist_ok=True)
    if rebuild_geometry or not (OUT/'geometry.json').exists():
        from scripts.missions.psyche_load_path_cad import build_models
        geometry=build_models(TASK,OUT,a)
    else:
        geometry=json.loads(read(OUT/'geometry.json'))
    sources={phase:ledger(b,c,phase,geometry) for phase in ('departure','handoff','integrated')}
    write(OUT/'parameters.json',dict(config=a,hub={ph:src[1] for ph,src in sources.items()}))
    return a,sources


def jobs(a,sources,reuse):
    for name,n,phase,bias,frac,seam,pads in cases(a):
        points=[] if phase=='fixed' else sources[phase][0]
        layers=sections(a,bias,frac,seam)
        deck_cfg={**a,'depth_elements':2} if name.endswith('_two_layers') else a
        text,nodes,elems,root=deck(deck_cfg,n,points,layers,pads)
        dat=solve(OUT,name,text,reuse)
        rows=re.findall(r'^\s*(\d+)\s+([-+.0-9E]+)\s+([-+.0-9E]+)\s+([-+.0-9E]+)\s+([-+.0-9E]+)\s*$',dat,re.M)
        print(name, len(elems), rows[6 if points else 0][3],flush=True)
        yield name,n,phase,bias,frac,seam,pads,points,layers,nodes,elems,root,dat,rows

def gauss_shape():
    # Serendipity C3D20 interpolation, 2 x 2 x 2 reduced integration.
    signs=np.array([[-1,-1,-1],[1,-1,-1],[1,1,-1],[-1,1,-1],
                    [-1,-1,1],[1,-1,1],[1,1,1],[-1,1,1]])
    edges=[(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)]
    values=[]
    for xi in signs/math.sqrt(3):
        line=list(np.prod(1+signs*xi,axis=1)*(signs@xi-2)/8)
        for i,j in edges:
            mid=(signs[i]+signs[j])/2
            line.append(np.prod(np.where(mid==0,1-xi**2,1+mid*xi))/4)
        values.append(line)
    return np.array(values)


def displacement(block,n):
    raw=block.split('for set ALLN and time',1)[1].split('\n',1)[1].strip().split('\n\n',1)[0]
    values=np.fromstring(raw,sep=' ').reshape(-1,4)
    check(values.shape==(n,4) and np.array_equal(values[:,0],np.arange(1,n+1)), 'incomplete CCX displacement output')
    return values[:,1:]


def modal_audit(nodes,elems,layers,points,modes):
    # Check inertia from input coordinates, not the reduced-coordinate participation table.
    ix=np.array([ids for g,ids in elems])-1
    vol=np.prod(np.ptp(nodes[ix[:,:8]],axis=1),axis=1)
    dm=vol*np.array([layers[g]['rho'] for g,_ in elems])
    weight=np.r_[np.repeat(dm/8,8),[m for m,x in points]]
    N=gauss_shape()
    def evaluate(v):
        field=np.einsum('ij,ejk->eik',N,v[ix]).reshape(-1,3)
        if points:
            field=np.vstack([field,v[-len(points):]])
        return field
    pos=evaluate(nodes)
    center=np.average(pos,axis=0,weights=weight)
    z=np.stack([evaluate(v) for v in modes])
    gram=np.einsum('ink,jnk,n->ij',z,z,weight)
    err=float(np.max(np.abs(gram-np.eye(len(modes)))))
    inertia_fraction=float(np.sum(weight[:len(dm)*8]*np.sum(z[0,:len(dm)*8]**2,axis=1))/gram[0,0])
    stats=dict(mass_kg=weight.sum(),centroid_m=center.tolist(),modal_gram_error=err,
               first_wing_kinetic_fraction=inertia_fraction)
    if points:
        momentum=np.sum(weight[:,None]*z[0],axis=0)
        angular=np.sum(weight[:,None]*np.cross(pos-center,z[0]),axis=0)
        stats.update(relative_linear_momentum=np.linalg.norm(momentum)/math.sqrt(weight.sum()*gram[0,0]),
                     relative_angular_momentum=np.linalg.norm(angular)/math.sqrt(weight@np.sum((pos-center)**2,axis=1)*gram[0,0]))
    return stats


def mac(x,y):
    return float((x@y)**2/((x@x)*(y@y)))


def compare_curve(xyz,u,ns):
    # Common physical stations across both midlines, normalised only for comparison.
    curves=[]
    for side in [-1,1]:
        mask=(np.abs(xyz[:,1])<1e-8)&(np.abs(xyz[:,2]-.0125)<1e-8)&(side*xyz[:,0]>1.77)
        order=np.argsort(side*xyz[mask,0])
        curves.append(np.interp(ns,side*xyz[mask,0][order],u[mask,2][order]))
    return np.concatenate(curves)


def assess(a,sources,job):
    name,n,phase,bias,frac,seam,pads,points,layers,nodes,elems,root,dat,rows=job
    expected=6 if points else 0
    freq=np.array([float(x[3]) for x in rows])
    eig=np.array([float(x[1]) for x in rows])
    check(len(rows)==expected+6 and np.isfinite(eig).all(), f'{name} eigenvalues')
    check(np.sum(np.abs(eig)<(2*math.pi*a['rigid_cut_hz'])**2)==expected
          and np.all(eig[expected:]>0), f'{name} rigid modes')
    blocks=dat.split('E I G E N V A L U E    N U M B E R')
    modes=[displacement(block,len(nodes)) for block in blocks[1+expected:]]
    audit=modal_audit(nodes,elems,layers,points,modes)
    if points:
        target=sources[phase][1]
        check(abs(audit['mass_kg']-target['total_mass_kg'])<1e-5 and
              np.linalg.norm(np.array(audit['centroid_m'])*1000-target['total_cg_mm'])<1e-5, '3D mass audit')
    else:
        check(abs(audit['mass_kg']-90)<1e-5, 'single wing mass')
    u=modes[0]
    tip=a['length']+a['half_bus']+a['gap']
    right=np.isclose(nodes[:,0],tip)
    left=np.isclose(nodes[:,0],-tip)
    scale=np.max(np.abs(u[:,2]))*np.sign(u[right,2].mean())
    check(abs(scale)>1e-6, 'unexpected first mode shape')
    u=u/scale
    metadata=dict(case=name,phase=phase,mesh=n,nodes=len(nodes),solids=len(elems),bias=bias,
                  face_fraction=frac,seam_ei_ratio=seam,root='two_pads' if pads else 'full_edge',
                  rigid_modes=expected, max_rigid_abs_hz=math.sqrt(max(abs(eig[:expected]),default=0))/(2*math.pi),
                  **{f'f{k+1}_hz':v for k,v in enumerate(freq[expected:])},
                  tip_plus_z=u[right,2].mean(),tip_minus_z=u[left,2].mean() if points else None,
                  static_max_abs_z_mm=None,mac_centerline=None,change_pct=None)
    metadata.update(root_force_z_n=None,root_moment_y_nm=None,force_error_pct=None,
                    moment_error_pct=None,through_depth=2 if name.endswith('_two_layers') else 1)
    if points:
        metadata['hub_relative_z']=u[-len(points):,2].mean()
    else:
        metadata['hub_relative_z']=None
        stat=displacement(blocks[0],len(nodes))
        metadata['static_max_abs_z_mm']=np.abs(stat[:,2]).max()*1000
        block=dat.split('forces (fx,fy,fz) for set BASE')[1].split('total force')[0]
        rec=np.fromstring(block.split('\n',1)[1],sep=' ').reshape(-1,4)
        loc=nodes[rec[:,0].astype(int)-1]-[a['half_bus']+a['gap'],0,0]
        rz=rec[:,3].sum()
        my=np.cross(loc,rec[:,1:]).sum(axis=0)[1]
        f=audit['mass_kg']*a['acceleration']
        moment=f*(audit['centroid_m'][0]-a['half_bus']-a['gap'])
        metadata.update(root_force_z_n=rz,root_moment_y_nm=my,
                        force_error_pct=100*(rz/f-1),moment_error_pct=100*(abs(my)/moment-1))
        check(abs(rz/f-1)<.005 and abs(abs(my)/moment-1)<.005,'static reaction equilibrium')
    return metadata, audit, u


def post(a,sources,reuse=True):
    cases_out=[]; checks={}; samples={}; modes=[]
    ns=np.linspace(a['half_bus']+a['gap'],a['length']+a['half_bus']+a['gap'],101)
    for job in jobs(a,sources,reuse):
        name,n,phase,bias,frac,seam,pads,points,layers,nodes,elems,root,dat,rows=job
        meta,audit,u=assess(a,sources,job)
        cases_out.append(meta)
        checks[name]=audit
        if name.split('_')[-1].isdigit():
            samples[name]=compare_curve(nodes,u,ns)
        if n==max(a['mesh_levels']) and (name in samples or name=='integrated'):
            table(OUT/(name+'_mode1.csv'),[dict(node=i+1,x_m=x,y_m=y,z_m=z,ux_rel=dx,uy_rel=dy,uz_rel=dz)
                                          for i,((x,y,z),(dx,dy,dz)) in enumerate(zip(nodes,u))])
            for order,rec in enumerate(rows,1):
                modes.append(dict(case=name,solver_no=order,elastic_no=order-6 if order>6 else None,
                                  eigenvalue_s2=float(rec[1]),frequency_hz=float(rec[3]),
                                  abs_equiv_hz=math.sqrt(abs(float(rec[1])))/(2*math.pi)))
    idx={v['case']:v for v in cases_out}
    for family in ['uniform','inboard']:
        for n,prev in zip(a['mesh_levels'][1:],a['mesh_levels']):
            key=f'{family}_{n}'
            other=f'{family}_{prev}'
            idx[key]['mac_centerline']=mac(samples[key],samples[other])
            idx[key]['change_pct']=100*(idx[key]['f1_hz']/idx[other]['f1_hz']-1)
    table(OUT/'cases.csv',cases_out)
    table(OUT/'eigenvalues.csv',modes)
    table(OUT/'centerlines.csv',[dict(x_m=x,**{k:v[i] for k,v in samples.items()})
                               for i,x in enumerate(np.r_[-ns,ns])])
    write(OUT/'audit.json',checks)
    write(OUT/'sections.json',{s:sections(a,k,a['face_fraction_of_panel_mass'],a['seam_ei_fraction'])
                               for s,k in [('uniform',0),('inboard',a['inboard_redistribution'])]})
    for key in samples:
        print(key,idx[key]['f1_hz'],idx[key]['mac_centerline'],checks[key]['modal_gram_error'])
    return idx,checks

def benchmark(a,reuse):
    # Limit case: prismatic single plate, nu=0, uniform section without a weak seam.
    bar={**a,'nu':0.0}
    layers=sections(bar,0.,a['face_fraction_of_panel_mass'],1.)
    text,nodes,_,_=deck(bar,a['sensitivity_mesh'],[],layers,False)
    dat=solve(OUT,'reference_strip',text,reuse)
    row=dat.split('P A R T I C I P A T I O N')[0].split('E I G E N V A L U E   O U T P U T')[1]
    hz=float(re.search(r'^\s*1\s+\S+\s+\S+\s+(\S+)',row,re.M)[1])
    static=displacement(dat.split('E I G E N V A L U E   O U T P U T')[0],len(nodes))
    tip=np.isclose(nodes[:,0],max(nodes[:,0]))
    uz=abs(np.mean(static[tip,2]))
    mu=layers['IN']['kg_m2']*a['width']
    EI=layers['IN']['EI_nm2']
    est=1.8751040687**2/(2*math.pi*a['length']**2)*math.sqrt(EI/mu)
    defl=mu*a['acceleration']*a['length']**4/(8*EI)
    result=dict(ccx_hz=hz,analytical_hz=est,frequency_error_pct=100*(hz/est-1),
                ccx_m=uz,analytical_m=defl,deflection_error_pct=100*(uz/defl-1))
    write(OUT/'benchmark.json',result)
    return result

def plot_modes(a,idx):
    """Numerical field plots, no geometric or physical amplitude implied."""
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt
    from matplotlib.patches import Rectangle
    from matplotlib import font_manager
    if Path('C:/Windows/Fonts/msyh.ttc').exists():
        font_manager.fontManager.addfont('C:/Windows/Fonts/msyh.ttc')
    plt.rcParams.update({'font.family':'sans-serif',
                         'font.sans-serif':['Microsoft YaHei','Noto Sans CJK SC','DejaVu Sans'],
                         'axes.unicode_minus':False})
    mode=idx['integrated']
    dat=read(OUT/'ccx/integrated/integrated.dat')
    parts=dat.split('E I G E N V A L U E    N U M B E R')
    xyz=np.loadtxt(OUT/'integrated_mode1.csv',delimiter=',',skiprows=1,usecols=(1,2,3))
    fig,axes=plt.subplots(2,1,figsize=(11,6.6))
    fig.subplots_adjust(left=.078,right=.88,top=.865,bottom=.15,hspace=.46)
    fig.suptitle('巡航展开态   /   双翼法向弹性振型',x=.075,y=.975,ha='left',size=16,color='#15344a')
    for i,ax in enumerate(axes):
        z=displacement(parts[7+i],len(xyz))[:,2]
        tip=z[np.isclose(xyz[:,0],np.max(xyz[:,0]))].mean()
        z=z/np.max(np.abs(z))*np.sign(tip)
        ax.add_patch(Rectangle((-a['half_bus'],-2.1),a['half_bus']*2,4.2,
                               facecolor='#e5ebf0',ec='#667884',linewidth=1))
        ax.text(0,0,'刚性本体',ha='center',va='center',color='#3a5368')
        for side in [-1,1]:
            mask=np.isclose(xyz[:,2],a['depth']/2)&(xyz[:,0]*side>a['half_bus'])
            x,y=xyz[mask,:2].T
            artist=ax.tripcolor(x,y,z[mask],shading='gouraud',cmap='RdBu_r',vmin=-1,vmax=1)
            joint=side*(a['half_bus']+a['gap']+a['length']/2)
            ax.plot([joint,joint],[-2.5,2.5],lw=.9,color='#647689',ls='--')
        ax.set(xlim=(-12,12),ylim=(-2.7,2.7),ylabel='Y  /  m',yticks=[-2.5,0,2.5])
        ax.set_aspect('equal')
        ax.set_title(f"弹性第 {i+1} 阶    {mode[f'f{i+1}_hz']:.4f} Hz     "+('同向弯曲' if i==0 else '反向弯曲'),
                     loc='left',size=11,color='#15344a')
        ax.spines[:].set_color('#c3cfd4')
    axes[1].set_xlabel('X  /  m')
    fig.colorbar(artist,cax=fig.add_axes([.9,.23,.015,.56]),label='各阶独立归一化的 Z 向位移')
    fig.text(.075,.035,'上表面节点插值。颜色表示相对振幅和相位，灰色本体未着色。第 7、8 个特征对，前 6 个为刚体运动。',size=10,color='#405864')
    fig.savefig(OUT/'elastic_modes.png',dpi=190)
    plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reuse',action='store_true',help='Reuse matching successful CCX decks locally')
    args=parser.parse_args()
    a,sources=prepare(True)
    benchmark_data=benchmark(a,args.reuse)
    idx,audits=post(a,sources,args.reuse)
    fine=max(a['mesh_levels'])
    ref=idx[f'uniform_{fine}']
    alt=idx[f'inboard_{fine}']
    check(all(abs(row['change_pct'])<2 and row['mac_centerline']>.995 for row in (ref,alt)),
          'refine plane mesh or inspect possible mode switching')
    check(all(abs(benchmark_data[key])<1 for key in ('frequency_error_pct','deflection_error_pct')),
          'check prismatic beam limit')
    for name,row in audits.items():
        check(row['modal_gram_error']<1e-3,'mass orthonormality: '+name)
        if 'relative_linear_momentum' in row:
            check(max(row['relative_linear_momentum'],row['relative_angular_momentum'])<1e-3,
                  'rigid-body leakage: '+name)
    plot_modes(a,idx)
    result=dict(scope='candidate rigid hub with two continuous equivalent plates, not qualification',
                freeze=False,model='integrated',first_elastic_hz=idx['integrated']['f1_hz'],
                period_s=1/idx['integrated']['f1_hz'],cases_including_benchmark=len(idx)+1,
                same_hub_frequency_rise_pct=(alt['f1_hz']/ref['f1_hz']-1)*100,
                fixed_wing_deflection_reduction_pct=100*(1-idx['inboard_static']['static_max_abs_z_mm']/
                                                        idx['uniform_static']['static_max_abs_z_mm']),
                sources={p.relative_to(ROOT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest()
                         for p in [CONFIG,TASK/'inputs/baseline.yaml',TASK/'outputs/baseline.json',
                                  TASK/'mission_merge_v5_2/mission_candidate.json',ROOT/'configs/materials.yaml',
                                  Path(__file__).resolve(),Path(__file__).with_name('psyche_load_path_cad.py'),
                                  *sorted((TASK/'outputs/cad').glob('*.step'))]})
    write(OUT/'summary.json',result)
    print(OUT, result['first_elastic_hz'])


if __name__ == '__main__':
    main()

