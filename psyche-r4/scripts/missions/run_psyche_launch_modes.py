"""Stowed R4 launcher-interface study in SI. Equivalent elastic frame, physical inertia."""
import argparse
import json
import sys
from pathlib import Path
import re
import hashlib
import numpy as np
from scipy.linalg import eigh, solve_triangular
import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts.missions.run_psyche_modal import TASK, setup, read, check, write, table, solve, ledger

OUT = TASK/'launch_modes_R4'
CONF = TASK/'launch_modes.yaml'
GEO = TASK/'mechanics_R4/geometry.json'
STEP = TASK/'outputs/cad/launch_stowed.step'


def cad_points():
    import cadquery as cq
    boxes = {}
    for item in cq.Assembly.importStep(str(STEP)).children:
        bb = item.toCompound().BoundingBox()
        boxes[item.name] = np.round([[getattr(bb,k+s)/1000 for k in 'xyz']
                                    for s in ['min','max']],7)
    result = {}
    for name in ['port','starboard']:
        leaves = np.array([boxes[f'{name}_solar_leaf_{i}'] for i in range(1,5)])
        locks = [boxes[f'{name}_hold_down_{i}'].mean(0).tolist() for i in range(1,5)]
        result[name] = dict(center=leaves.mean((0,1)).tolist(),
                            size=(leaves[:,1].max(0)-leaves[:,0].min(0)).tolist(),locks=locks)
    return result, {k:v.tolist() for k,v in boxes.items()}


def cloud(kg, center, J):
    """Six particles preserving the centroid and inertia tensor, not physical joint locations."""
    w,V = np.linalg.eigh((np.eye(3)*np.trace(J)/2-J)/kg)
    check(min(w)>-1e-8,'invalid inertia')
    return [(kg/6,center+s*V[:,j]*np.sqrt(3*max(u,0))) for j,u in enumerate(w) for s in (-1,1)]


def tensors(particles):
    m = sum(q for q,x in particles)
    cg = sum(q*x for q,x in particles)/m
    cov = sum(q*np.outer(x-cg,x-cg) for q,x in particles)
    return m,cg,np.eye(3)*np.trace(cov)-cov


def load():
    b,c,a = setup()
    geo = json.loads(read(GEO))
    l = ledger(b,c,'integrated',geo)[1]
    cfg = yaml.safe_load(read(CONF))
    check(cfg['axis']=='Z' and min(cfg['mesh_divisions'])>0,'Z launch only')
    wings,boxes = cad_points()
    for wing_name,w in wings.items():
        x = np.array(w['size'])
        kg = b['solar_wing_detail']['structure']['wing_mass_kg']
        l['components'].append(dict(name=wing_name,
            kg=kg,center_m=w['center'],inertia_kg_m2=np.diag(kg*(x@x-x*x)/12).tolist()))
    check(not geo['overlaps'] and cfg['closure_equivalent_kg']<=geo['remainder_excluding_fasteners_kg'],
          'structure allocation or interference')
    return b,a,l,cfg,wings,boxes


def rail_k(b,E,name):
    """Two pad port stiffness, Euler-Bernoulli flexibility plus end springs. SI."""
    src = b['equipment_supports']
    section = src['cases'][src['selected']]
    g = b['inputs']['overall_integration']['equipment_support_screen'][name]
    L = g['span_mm']/1000
    u = (L-g['pad_spacing_mm']/1000)/2
    kj = src['joint_design'][name]['target_joint_stiffness_n_mm']*1000
    A = section['section_area_mm2']*1e-6
    ka = 1/(1/kj + u/(E*A))
    mid = E*A/(L-2*u)
    out = [np.array([[ka+mid,-mid],[-mid,ka+mid]])]
    R = np.array([[L-u,u],[u,L-u]])/L
    for axis in ['lateral','vertical']:
        ei = section['load_cases'][name+'_'+axis]['bending_rigidity_n_mm2']*1e-6
        diag = u*u*(L-u)**2/(3*L*ei)
        cross = u*u*(L*L-2*u*u)/(6*L*ei)
        out.append(np.linalg.inv(np.array([[diag,cross],[cross,diag]])+R.T@R/kj))
    return out,g


def rigidity(a,l,cfg):
    """Smeared thin-wall section. Web mass includes cutouts. Closures are hypothetical."""
    E = a['e']
    G = E/(2+2*cfg['nu'])
    B,H,L = 2*cfg['web_x_m'],cfg['web_depth_m'],cfg['web_height_m']
    mw = sum(r['kg'] for r in l['components'] if r['name'].endswith('_web'))
    aw = cfg['web_elastic_efficiency']*mw/(L*a['rho'])
    ac = cfg['closure_efficiency']*cfg['closure_equivalent_kg']/(L*a['rho'])
    J = 4*(B*H)**2/(4*H*H/aw+4*B*B/ac)
    return dict(EA=E*(aw+ac),GJ=G*J,GAx=G*ac*cfg['shear_factor'],GAy=G*aw*cfg['shear_factor'],
                EIx=E*H**2*(aw/12+ac/4),EIy=E*B**2*(aw/4+ac/12),
                effective_web_area_m2=aw,effective_closure_area_m2=ac)


def variable_z(row):
    """Line distribution with CAD centroid and second moments preserved."""
    m = row['kg']
    c,J = np.array(row['center_m']),np.array(row['inertia_kg_m2'])
    if not row['name'].endswith('_web') and row['name']!='primary_structure':
        return [(c[2],cloud(m,c,J))]
    cov = (np.eye(3)*np.trace(J)/2-J)/m
    direction = cov[:,2]/np.sqrt(cov[2,2])
    rest = cov-np.outer(direction,direction)
    n = 96
    u = np.arange(n)-(n-1)/2
    return [(x[2],cloud(m/n,x,(np.trace(rest)*np.eye(3)-rest)*m/n))
            for x in c+(u/u.std())[:,None]*direction]


def frame(z,n):
    """Rigid cross section in a flexible beam. Local rotations are in radians."""
    eye = np.eye(6*n)
    def point(i,r):
        x,y,h = np.array(r)-z[i]
        return np.array([[1,0,0,0,h,-y],[0,1,0,-h,0,x],[0,0,1,y,-x,0]])@eye[6*i:6*i+6]
    return eye.reshape(n,6,6*n),point


def build(data,div,clamp=False,base=1,lock=1,web=1,closure=1,joints=1):
    b,a,l,orig,wings,boxes = data
    cfg = orig.copy()
    cfg['web_elastic_efficiency'] *= web
    cfg['closure_efficiency'] *= closure
    r = rigidity(a,l,cfg)
    special = ['tank','return_mount','port','starboard']
    rails = {k:rail_k(b,a['e'],k) for k in special[:2]}
    anchors = sorted(set([cfg['base_z_m'],0.,cfg['base_z_m']+cfg['web_height_m']]+
                    [x[2] for w in wings.values() for x in w['locks']]+
                    [g['rail_center_z_mm']/1000 for _,g in rails.values()]))
    h = np.concatenate([np.linspace(x,y,div,endpoint=False) for x,y in zip(anchors,anchors[1:])]+
                       [np.array(anchors[-1:])])
    nh = len(h)
    names = [f'bus_{i}' for i in range(nh)]+special
    origins = np.zeros((len(names),3))
    origins[:nh,2] = h
    nodes = [[] for _ in names]
    reference = []
    def split(level):
        if level<=h[0]:
            return [(0,1.)]
        if level>=h[-1]:
            return [(nh-1,1.)]
        i = int(np.searchsorted(h,level))
        f = (level-h[i-1])/(h[i]-h[i-1])
        return [(j,s) for j,s in [(i-1,1-f),(i,f)] if s>1e-10]
    route = {'cruise_propulsion_and_tank':'tank','Xe':'tank','return_loaded_no_sample':'return_mount',
             'return_mount':'return_mount','port':'port','starboard':'starboard'}
    for row in l['components']:
        name = row['name']
        for level,pts in variable_z(row):
            reference.extend(pts)
            targets = [(names.index(route[name]),1.)] if name in route else split(level)
            for j,s in targets:
                nodes[j].extend([(m*s,p) for m,p in pts])
    particles = []
    for i,group in enumerate(nodes):
        if not group:
            continue
        mass,cg,I = tensors(group)
        if i>=nh:
            origins[i] = cg
        particles.extend((i,m,p) for m,p in cloud(mass,cg,I))
    total,cg,I = tensors([(m,p) for i,m,p in particles])
    check(abs(total-l['total_mass_kg'])<1e-6 and np.allclose(1000*cg,l['total_cg_mm'],atol=1e-6)
          and np.allclose(I,tensors(reference)[2],atol=1e-6),'stowed inertia')
    q,point = frame(origins,len(names))
    terms = []
    def add(key,k,du):
        check(k>0,'stiffness')
        terms.append((key,k,du))
    for i,L in enumerate(np.diff(h)):
        delta = q[i+1]-q[i]
        avg = (q[i+1]+q[i])/2
        for j,key in enumerate(['EA','EIx','EIy','GJ'],2):
            add('frame',r[key]/L,delta[j])
        for j,rot,sign,ei,ga in [(0,4,1,'EIy','GAx'),(1,3,-1,'EIx','GAy')]:
            add('frame',1/(L/r[ga]+L**3/(12*r[ei])),delta[j]-sign*L*avg[rot])
    feet = []
    for sx in [-1,1]:
        for sy in [-1,1]:
            foot = np.r_[np.array(cfg['base_xy_half_m'])*[sx,sy],h[0]]
            feet.append(foot.tolist())
            if not clamp:
                for k,v in zip(cfg['base_per_point_MN_m'],point(0,foot)):
                    add('base',base*k*1e6,v)
    for name,w in wings.items():
        for pos in w['locks']:
            i = int(np.argmin(abs(h-pos[2])))
            for k,v in zip(cfg['lock_per_point_MN_m'],point(names.index(name),pos)-point(i,pos)):
                add('locks',lock*k*1e6,v)
    for name,(ks,g) in rails.items():
        z = g['rail_center_z_mm']/1000
        idx = int(np.argmin(abs(h-z)))
        y = origins[names.index(name),1]
        for dy in g['rail_offsets_y_mm']:
            D = []
            for s in [-1,1]:
                pos = [s*g['pad_spacing_mm']/2000,y+dy/1000,z]
                D.append(point(names.index(name),pos)-point(idx,pos))
            for K,Dj in zip(ks,np.array(D).transpose(1,0,2)):
                for vec in np.linalg.cholesky(K).T@Dj:
                    add(name,1e6*joints,vec/1000)
    start = 6 if clamp else 0
    masses = [(i,m,p,point(i,p)[:,start:]) for i,m,p in particles]
    return dict(terms=[(key,k,u[start:]) for key,k,u in terms if np.any(u[start:])],
                mass=masses, names=names,origins=origins, start=start, rigidity=r,kg=total,
                cg=cg,inertia=I,feet=feet)


def independent(model):
    M = sum(m*A.T@A for _,m,p,A in model['mass'])
    K = sum(k*np.outer(v,v) for key,k,v in model['terms'])
    L = np.linalg.cholesky(K)
    B = solve_triangular(L,np.eye(len(K)),lower=True)
    w,Y = eigh(B@M@B.T)
    take = np.flatnonzero(w>max(w)*1e-11)[::-1]
    freq = 1/np.sqrt(w[take])/(2*np.pi)
    U = (B.T@Y[:,take])/np.sqrt(w[take])
    err = max(np.linalg.norm(K@u-(2*np.pi*f)**2*(M@u))/np.linalg.norm(K@u)
              for f,u in zip(freq[:18],U.T))
    mass = np.array([m for _,m,p,A in model['mass']])
    field = np.einsum('iaj,jk->kia',np.array([A for *_,A in model['mass']]),U)
    part = np.einsum('i,kia->ka',mass,field)**2/model['kg']
    kinetic = {}
    for j,name in enumerate(model['names']):
        select = np.array([i==j for i,m,p,A in model['mass']])
        key = 'bus' if name.startswith('bus') else name
        kinetic[key] = kinetic.get(key,0)+np.einsum('i,kia,kia->k',mass*select,field,field)
    energy = {}
    for key,k,v in model['terms']:
        energy[key] = energy.get(key,0)+k*(v@U/(2*np.pi*freq))**2
    check(np.max(abs(sum(kinetic.values())[:18]-1))<1e-6 and np.max(abs(sum(energy.values())[:18]-1))<1e-6,
          'mode energy normalization')
    return dict(freq=freq,part=part,field=field,kinetic=kinetic,energy=energy,err=err,
                U=np.pad(U,((model['start'],0),(0,0))),mass=mass)


def deck(model,count):
    # Independent nodes store frame translations and rotations; dummy DOFs are constrained.
    pts = []
    def node(x):
        pts.append(x)
        return len(pts)
    for p in model['origins'][model['start']//6:]:
        node(p)
        node(p+[0,0,0.01])
    base = node([0,0,0])
    records = ['*BOUNDARY',f'{base},1,3']
    # An orthogonal basis keeps the CCX constraint graph complete for each sectional block.
    basis = np.eye(6)-np.ones((6,6))/3  # orthogonal Householder reflection
    def eq(n,j,u):
        u = (u.reshape(-1,6)@basis).ravel()
        idx = np.flatnonzero(abs(u)>1e-13)
        if not len(idx):
            records.extend(['*BOUNDARY',f'{n},{j},{j}'])
            return
        items = [f'{n},{j},1.']+[f'{i//3+1},{i%3+1},{-u[i]:.12g}' for i in idx]
        records.extend(['*EQUATION',str(len(items))]+[','.join(items[i:i+3]) for i in range(0,len(items),3)])
    elem = 0
    for key,k,u in model['terms']:
        elem += 1
        end = node([1,0,0])
        records.extend([f'*ELEMENT,TYPE=SPRINGA,ELSET=K{elem}',f'{elem},{base},{end}',
                        f'*SPRING,ELSET=K{elem}','','%.10e'%k,'*BOUNDARY',f'{end},2,3'])
        eq(end,1,u)
    start = len(pts)+1
    for i,m,p,A in model['mass']:
        elem += 1
        n = node(p)
        records.extend([f'*ELEMENT,TYPE=MASS,ELSET=M{elem}',f'{elem},{n}',
                        f'*MASS,ELSET=M{elem}',f'{m:.12g}'])
        for j,u in enumerate(A,1):
            eq(n,j,u)
    lines = ['*HEADING','Stowed R4 equivalent beam, spring coordinates and inertia particles SI','*NODE']
    lines.extend(str(i)+','+','.join(f'{x:.12g}' for x in p) for i,p in enumerate(pts,1))
    lines.extend(['*NSET,NSET=PARTICLES,GENERATE',f'{start},{len(pts)},1']+records+
                 ['*STEP','*FREQUENCY',str(count),'*NODE PRINT,NSET=PARTICLES','U','*NODE FILE,NSET=PARTICLES',
                  'U','*END STEP'])
    return '\n'.join(lines)+'\n'


def verify(model,res,tag,count,reuse):
    dat = solve(OUT,tag,deck(model,count),reuse)
    check("*ERROR" not in read(OUT/"ccx"/tag/(tag+".log")),"CCX assembly error")
    hz = np.array([float(line.split()[3]) for line in dat.split('(RAD/TIME)')[-1].split('P A R T')[0].splitlines()
                   if len(line.split())==5 and line.split()[0].isdigit()])
    blocks = dat.split('for set PARTICLES and time')[1:]
    fields = np.array([np.fromstring(u.split('\n',1)[1].strip().split('\n\n',1)[0],sep=' ').reshape(-1,4)[:,1:]
                       for u in blocks])
    check(len(hz)==len(fields)==count and min(hz)>0,'incomplete CCX solution')
    mac = np.einsum('i,kia,kia->k',res['mass'],res['field'][:count],fields)**2/np.einsum(
        'i,kia,kia->k',res['mass'],fields,fields)
    drift = abs(hz/res['freq'][:count]-1)
    check(max(drift)<1e-4 and min(mac)>.999,'CCX cross-check')
    return hz,mac


def scenarios(cfg):
    levels = cfg['mesh_divisions']
    for n in levels:
        for clamp in (False,True):
            tag = 'fixed' if clamp else 'elastic'
            yield (tag if n==max(levels) else tag+'_n'+str(n)), n, dict(clamp=clamp)
    for key,pair in dict(base=[.25,4],lock=[.1,4],web=[.5,1.5],closure=[.1,2],joints=[.5,2]).items():
        for label,value in zip(('soft','stiff'),pair):
            yield key+'_'+label,max(levels),{key:value}
    yield 'fixed_weak_closure',max(levels),dict(clamp=True,closure=.1)


def axes(res,cfg):
    return [int(np.flatnonzero(p>=cfg['first_participating_fraction'])[0]) for p in res['part'].T]


def evaluate(tag,n,opts,data,reuse):
    cfg = data[3]
    count = cfg['ccx_modes']
    model = build(data,n,**opts)
    r = independent(model)
    hz,mac = verify(model,r,tag,count,reuse)
    ids = axes(r,cfg)
    immobile = sum(m for i,m,p,A in model['mass'] if not np.any(A))
    check(np.max(abs(r['part'].sum(0)-(1-immobile/model['kg'])))<1e-6,'participation closure')
    check(max(ids)<count and r['err']<1e-6,'incomplete directional modes or residual')
    rows = []
    for j,f in enumerate(hz):
        row = dict(case=tag,mode=j+1,ccx_hz=f,matrix_hz=r['freq'][j],mac=mac[j])
        for key in ['kinetic','energy']:
            row.update({key+'_'+k:v[j] for k,v in r[key].items()})
        row.setdefault('energy_base',0.)
        for i,x in enumerate('XYZ'):
            row[x+'_eff_fraction'] = r['part'][j,i]
        rows.append(row)
    main = dict(case=tag,divisions=n,elements=len(model['names'])-5,clamp=bool(opts.get('clamp')),
                **{k:opts.get(k,1) for k in ['base','lock','web','closure','joints']},
                f1_hz=hz[0],mass_at_fixed_section_kg=immobile,
                max_freq_relative_error=max(abs(hz/r['freq'][:count]-1)),min_mac=min(mac),
                max_residual=r['err'])
    for i,x in enumerate('XYZ'):
        j = ids[i]
        main.update({x+'_mode':j+1,x+'_hz':hz[j],x+'_eff_fraction':r['part'][j,i],
                     x+'_cum_fraction':r['part'][:count,i].sum()})
    if tag in ['elastic','fixed']:
        dofs = []
        for j,f in enumerate(hz):
            for name,c,v in zip(model['names'],model['origins'],r['U'][:,j].reshape(-1,6)):
                dofs.append(dict(mode=j+1,ccx_hz=f,station=name,x=c[0],y=c[1],z=c[2],
                                 ux=v[0],uy=v[1],uz=v[2],rx=v[3],ry=v[4],rz=v[5]))
        table(OUT/(tag+'_shapes.csv'),dofs)
    print(tag,'XYZ',hz[ids], 'max relative error',main['max_freq_relative_error'],flush=True)
    return main,rows,model,r


def run(reuse=False):
    OUT.mkdir(parents=True,exist_ok=True)
    data = load()
    b,a,l,cfg,wings,boxes = data
    cases,modes = [],[]
    for tag,n,opts in scenarios(cfg):
        row,details,model,r = evaluate(tag,n,opts,data,reuse)
        cases.append(row)
        modes.extend(details)
        if tag=='elastic':
            reference = (model,r)
    table(OUT/'cases.csv',cases)
    table(OUT/'modes.csv',modes)
    model,r = reference
    write(OUT/'mass.json',l)
    kdata = {}
    for k in ['tank','return_mount']:
        ks,g = rail_k(b,a['e'],k)
        kdata[k] = dict(geometry=g,pad_stiffness_N_m=[K.tolist() for K in ks])
    # Only a bounding-box screen of four hypothetical straight 100 mm square posts below the bus.
    hits = []
    for x,y,z in model['feet']:
        for name,(lo,hi) in boxes.items():
            if name!='bus_envelope' and lo[2]<-1.3 and lo[0]<x+.05 and hi[0]>x-.05 and lo[1]<y+.05 and hi[1]>y-.05:
                hits.append(name)
    src = [CONF,STEP,GEO,TASK/'outputs/baseline.json',TASK/'inputs/baseline.yaml',
           TASK/'mission_merge_v5_2/mission_candidate.json',TASK/'modal_screen.yaml',Path(__file__).resolve(),
           ROOT/'configs/materials.yaml',ROOT/'scripts/missions/run_psyche_modal.py']
    summary = dict(status='screen only, no launcher compliance decision',mass_kg=model['kg'],
                   stowed_cg_m=model['cg'].tolist(),stowed_inertia_kg_m2=model['inertia'].tolist(),
                   axes='Z longitudinal assumed',feet_m=model['feet'],external_column_box_hits=hits,
                   lowest_z_m=min(v[0][2] for v in boxes.values()),wings=wings,rigidity=model['rigidity'],
                   rails=kdata,config=cfg,sources={p.relative_to(ROOT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in src})
    write(OUT/'summary.json',summary)
    table(OUT/'panels.csv',[panel(data,n,bonded,reuse) for n in (1,2,3) for bonded in [False,True]])
    plot(reference,boxes,cfg,cases)
    return cases


def panel(data,level,bonded,reuse):
    """Local submodel only. Local X,Y,Z map to spacecraft Y,Z,X on starboard."""
    from scripts.missions.run_psyche_modal import sections
    b,a,l,cfg,wings,boxes = data
    stack = wings['starboard']
    T,L,W = stack['size']
    h = a['depth']
    c = np.array(stack['center'])
    offsets = np.array([np.mean(boxes[f'starboard_solar_leaf_{i}'],axis=0)[0]-c[0] for i in range(1,5)])
    lock = np.array(boxes['starboard_hold_down_4'])
    layer = sections(a,0.,a['face_fraction_of_panel_mass'],1.)['IN']
    EI = 4*layer['E_pa']*h**3/12
    if bonded:
        EI += a['e']*2*layer['skin_mm']/1000*(offsets@offsets)
    depth = T if bonded else h
    E = EI*12/depth**3
    mass = b['solar_wing_detail']['structure']['wing_mass_kg']
    def line(width,lo,hi,n):
        edges = [-width/2,-hi,-lo,lo,hi,width/2]
        return np.r_[np.concatenate([np.linspace(x,y,2*m*level,endpoint=False)
                         for x,y,m in zip(edges,edges[1:],n)]),edges[-1]]
    x = line(L,*lock[:,1],[2,1,10,1,2])
    y = line(W,*lock[:,2],[1,1,6,1,1])
    nodes,idx,fixed = [],{},[]
    for i,X in enumerate(x):
        for j,Y in enumerate(y):
            for k in range(3):
                if i%2+j%2+k%2>1:
                    continue
                nodes.append((X,Y,(k-1)*depth/2))
                idx[i,j,k] = len(nodes)
                if np.all(np.abs([X,Y])>=lock[0,1:]-1e-8) and np.all(np.abs([X,Y])<=lock[1,1:]+1e-8):
                    fixed.append(len(nodes))
    pts = [(0,0,0),(2,0,0),(2,2,0),(0,2,0),(0,0,2),(2,0,2),(2,2,2),(0,2,2),
           (1,0,0),(2,1,0),(1,2,0),(0,1,0),(1,0,2),(2,1,2),(1,2,2),(0,1,2),
           (0,0,1),(2,0,1),(2,2,1),(0,2,1)]
    lines = ['*HEADING','Equivalent stack YZX local coordinates, SI','*NODE,NSET=ALLN']
    lines.extend(f'{i},{X:.10g},{Y:.10g},{Z:.10g}' for i,(X,Y,Z) in enumerate(nodes,1))
    lines += ['*ELEMENT,TYPE=C3D20R,ELSET=STACK']
    count = 0
    for i in range(0,len(x)-1,2):
        for j in range(0,len(y)-1,2):
            count += 1
            ids = [idx[i+di,j+dj,k] for di,dj,k in pts]
            lines.extend([','.join(map(str,[count]+ids[:14]))+',',','.join(map(str,ids[14:]))])
    lines += ['*MATERIAL,NAME=EQ','*ELASTIC',f"{E:.11g},{a['nu']}",'*DENSITY',f'{mass/(L*W*depth):.12g}',
              '*SOLID SECTION,ELSET=STACK,MATERIAL=EQ','*NSET,NSET=LOCS']+[str(i) for i in fixed]
    lines += ['*BOUNDARY','LOCS,1,3','*STEP','*FREQUENCY','6','*NODE FILE','U','*END STEP']
    tag = ('bonded' if bonded else 'slip')+str(level)
    dat = solve(OUT,tag,'\n'.join(lines)+'\n',reuse)
    hz = [float(line.split()[3]) for line in dat.split('(RAD/TIME)')[-1].split('P A R T')[0].splitlines()
          if len(line.split())==5 and line.split()[0].isdigit()]
    check(len(hz)==6 and min(hz)>0 and '*ERROR' not in read(OUT/'ccx'/tag/(tag+'.log')),tag)
    print(tag,hz,flush=True)
    return dict(case=tag,elements=count,nodes=len(nodes),fixed=len(fixed),mass_kg=mass,thickness_m=depth,
                unit_width_EI_Nm=EI,E_Pa=E,**{f'f{i+1}_hz':f for i,f in enumerate(hz)})


def plot(reference,boxes,cfg,cases):
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt, font_manager
    if Path('C:/Windows/Fonts/msyh.ttc').exists():
        font_manager.fontManager.addfont('C:/Windows/Fonts/msyh.ttc')
    plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Microsoft YaHei','Noto Sans CJK SC',
                         'DejaVu Sans'],'axes.unicode_minus':False})
    model,r = reference
    navy,steel,orange,green,grey = '#102e48','#2472af','#c75422','#008279','#9caeba'
    fig,axs = plt.subplots(1,3,figsize=(12,5.85),sharey=True)
    fig.subplots_adjust(top=.78,bottom=.19,left=.06,right=.985,wspace=.15)
    fig.text(.055,.921,'发射收拢态   /   三个方向的首个显著整体振型',weight='bold',color=navy,fontsize=17)
    fig.text(.055,.864,'R4    ·    假设弹性支承    ·    Z 轴纵向    ·    各阶独立放大，虚线为初始位置',color='#47627a',fontsize=11)
    names,origin = model['names'],model['origins']
    for i,(ax,j) in enumerate(zip(axs,axes(r,cfg))):
        k = min(i,1)
        D = r['U'][:,j].reshape(-1,6)
        gain = .48/max(np.linalg.norm(r['field'][j],axis=1))
        if r['mass']@r['field'][j,:,i]<0:
            gain *= -1
        def draw(ids,p,col,ls='-',width=2):
            ids = np.array(ids)
            pp = p+gain*(D[ids,:3]+np.cross(D[ids,3:],p-origin[ids]))
            ax.plot(p[:,k],p[:,2],color=grey,lw=1,ls='--')
            ax.plot(pp[:,k],pp[:,2],color=col,lw=width,ls=ls)
        nh = len(names)-4
        side = [.868,1.7][k]
        for s in (-1,1):
            vec = np.zeros(3)
            vec[k] = s*side
            draw(range(nh),origin[:nh]+vec,steel)
        for idx in np.linspace(0,nh-1,7,dtype=int):
            if idx<nh:
                draw([idx,idx],origin[idx]+np.array([-vec,vec]),steel,width=1)
        for name,col in [('return_mount',orange),('tank',green)]:
            idx = names.index(name)
            if name=='return_mount':
                lo,hi = np.array(boxes['sample_return_vehicle'])
            else:
                lo,hi = origin[idx]-[.49,.49,.42],origin[idx]+[.49,.49,.42]
            P = np.tile(origin[idx],(5,1))
            P[:,k] = [lo[k],hi[k],hi[k],lo[k],lo[k]]
            P[:,2] = [lo[2],lo[2],hi[2],hi[2],lo[2]]
            draw([idx]*5,P,col)
        ax.set_title(f"{'XYZ'[i]}   ·   {j+1} 阶     {r['freq'][j]:.2f} Hz",color=navy,fontsize=12,pad=8)
        ax.set_xlabel(f"{'XY'[k]}  (m)       有效质量占比 {r['part'][j,i]:.1%}",color=navy)
        ax.set_aspect('equal')
        ax.set_xlim(-2.42,2.42)
        ax.set_ylim(-1.91,3.31)
        ax.tick_params(colors='#47627a',labelsize=9)
        ax.spines[:].set_visible(False)
        ax.grid(color='#e1e9ef',linewidth=.7)
        ax.set_axisbelow(True)
    axs[0].set_ylabel('Z  (m)',color=navy)
    for x,col,desc in [(.065,steel,'本体等效截面'),(.225,orange,'返回器'),(.346,green,'储箱组示意框')]:
        fig.text(x,.056,'━  '+desc,color=col,fontsize=10)
    fig.text(.532,.056,'图中仅绘主要质量组，位移不代表实际受载幅值。',color='#47627a',fontsize=10)
    fig.savefig(OUT/'launch_modes.png',dpi=170)
    plt.close(fig)


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--reuse',action='store_true')
    run(parser.parse_args().reuse)

