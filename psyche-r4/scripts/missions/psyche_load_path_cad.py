"""Assembly of the R4 equipment and candidate internal load paths, in millimetres."""
from itertools import combinations
import json
from pathlib import Path


def build_models(task, out, a):
    import cadquery as cq
    cad = task/'outputs/cad'
    b = json.loads((task/'outputs/baseline.json').read_text(encoding='utf-8-sig'))
    allocation = b['tank_end_connection']['remaining_primary_structure_kg_excluding_fasteners']
    assembly = cq.Assembly(name='cruise_open_bus')
    inner = cq.Assembly(name='load_paths')
    parts = {}
    extra = {}
    colors = {'frame':'#6A899E', 'socket':'#3B5D7E','tank':'#B2C3CC','insert':'#CA7346',
              'wing':'#204775','radio':'#288D9A','payload':'#E4A332','return':'#D87C3D',
              'bay':'#77AFA9','outer':'#647E95','rail':'#456B83','transfer':'#CC5531'}

    def put(name, shape, category, inside=True, study=False):
        if name in parts or not shape.isValid() or shape.Volume()<=0:
            raise ValueError(name)
        parts[name]=shape
        color=cq.Color(*[(v/255)**2.2 for v in bytes.fromhex(colors[category][1:])])
        assembly.add(shape,name=name,color=color)
        if inside:
            inner.add(shape,name=name,color=color)
        if study:
            extra[name]=shape.Volume()*a['rho']/1e9

    def box(x,y,z,center):
        return cq.Workplane('XY').box(x,y,z).translate(center).val()

    def tube(start,end,y,z,w,h,wall):
        mid=((start+end)/2,y,z)
        L=abs(end-start)
        return box(L,w,h,mid).cut(box(L+4,w-2*wall,h-2*wall,mid))

    def load(stem):
        return cq.Assembly.importStep(str(cad/(stem+'.step'))).children

    for item in load('cruise_deployed'):
        n=item.name
        if n=='bus_envelope':
            continue
        category='outer'
        if 'solar_leaf' in n:
            category='wing'
        elif n.startswith('S2'):
            category='payload'
        elif 'return' in n:
            category='return'
        elif 'reflector' in n:
            category='radio'
        elif 'transfer' in n:
            category='transfer'
        put(n,item.toCompound(),category,n in ('P1_transfer','sample_return_mount'))
    for key,category in [('internal_equipment','bay'),('equipment_support_rails','rail'),
                         ('tank_end_connections','socket')]:
        for item in load(key):
            if item.name!='cruise_propulsion_and_tank':
                put(item.name,item.toCompound(),category)
    tank=cq.importers.importStep(str(cad/'cruise_tank_envelope.step')).val()
    put('Xe_tank_envelope',tank,'tank')
    contacts=[]

    def meet(name,target):
        distance=parts[name].distance(parts[target])
        if distance>1e-4:
            raise ValueError(f'Gap {name} vs {target}: {distance} mm')
        contacts.append(dict(a=name,b=target,gap_mm=distance))

    for sign,side in [(-1,'port'),(1,'starboard')]:
        x=sign*868
        # Candidate 4 mm webs. Reserve bands at tank flanges, wing roots and upper rails.
        plate=cq.Workplane('XY').box(4,3400,2550).translate((x,0,25))
        for y0,y1 in [(-1580,-1330),(-1160,-80),(160,680),(920,1160),(1330,1580)]:
            for z0,z1 in [(-1140,-145),(145,1080)]:
                slot=cq.Workplane('XY').box(10,y1-y0,z1-z0).edges('|X').fillet(45)
                plate=plate.cut(slot.translate((x,(y0+y1)/2,(z0+z1)/2)))
        web=side+'_web'
        put(web,plate.val(),'frame',study=True)
        for j in (1,2):
            y=(j-1.5)*2500
            arm=f'{side}_wing_link_{j}'
            put(arm,tube(sign*870,sign*1750,y,0,220,160,2.5),'frame',study=True)
            meet(arm,web)
            meet(arm,f'{side}_root_mount_{j}')
            idx=j+(2 if sign>0 else 0)
            meet(web,f'bolt_flange_{idx}')
            meet(f'bolt_flange_{idx}',f'socket_{idx}')
            meet(f'socket_{idx}',f'tank_support_rail_{j}')
            # Proposed local saddles touch the existing geometric envelope, not a pressure vessel wall.
            y=420+(j-1.5)*760
            saddle=f'{side}_Xe_saddle_{j}'
            block=box(100,90,240,(sign*450,y,-655))
            put(saddle,block.cut(tank),'insert',study=True)
            meet(saddle,'Xe_tank_envelope')
            meet(saddle,f'tank_support_rail_{j}')
            y=-1050+(j-1.5)*800
            link=f'{side}_top_link_{j}'
            put(link,tube(sign*625,sign*866,y,1220,110,120,4),'frame',study=True)
            meet(link,web)
            rail=f'return_mount_support_rail_{j}'
            meet(link,rail)
            pad=f'{side}_return_pad_{j}'
            put(pad,box(100,90,20,(sign*400,y,1290)),'insert',study=True)
            meet(pad,rail)
            meet(pad,'sample_return_mount')
    overlaps=[]
    bounds={k:v.BoundingBox() for k,v in parts.items()}
    for left,right in combinations(parts,2):
        l,r=bounds[left],bounds[right]
        if any(min(getattr(l,k+'max'),getattr(r,k+'max'))-
               max(getattr(l,k+'min'),getattr(r,k+'min'))<=1e-5 for k in 'xyz'):
            continue
        volume=parts[left].intersect(parts[right]).Volume()
        if volume>1e-3:
            overlaps.append(dict(a=left,b=right,volume_mm3=volume))
    budget=allocation-sum(extra.values())
    checks={}
    for model in (inner,assembly):
        path=out/(model.name+'.step')
        model.export(str(path))
        imported=cq.importers.importStep(str(path)).val()
        bb=imported.BoundingBox()
        dims=[round(x,3) for x in (bb.xlen,bb.ylen,bb.zlen)]
        checks[path.name]=dict(components=len(model.children),solids=len(imported.Solids()),
                               valid=imported.isValid(),dimensions_mm=dims)
    distribution=[]
    for key,shape in parts.items():
        if key in extra or '_support_rail_' in key or key.startswith(('socket_', 'bolt_flange_')):
            mass=shape.Volume()*a['rho']/1e9
            if key.startswith(('socket_', 'bolt_flange_')):
                # Keep the conservative unperforated R4 connector allocation.
                i=key.split('_')[-1]
                pair=parts['socket_'+i].Volume()+parts['bolt_flange_'+i].Volume()
                candidate=next(c for c in b['tank_end_connection']['candidates']
                               if c['wall_mm']==b['tank_end_connection']['selected_wall_mm'])
                mass=shape.Volume()/pair*candidate['bracket_mass_kg']
            J=[[v/shape.Volume()*mass/1e6 for v in row] for row in cq.Shape.matrixOfInertia(shape)]
            distribution.append(dict(name=key,kg=mass,center_mm=shape.Center().toTuple(),inertia_kg_m2=J))
    if abs(sum(row['kg'] for row in distribution)+budget-285)>1e-5:
        raise ValueError('structure allocation')
    report=dict(structural_masses=distribution,basis='Candidate geometries only. Contact is not joint strength.',models=checks,
                envelope_kg_at_material_density=extra,mass_sum_kg=sum(extra.values()),
                before_kg=allocation,remainder_excluding_fasteners_kg=budget,
                interfaces=contacts,checked_pairs=len(parts)*(len(parts)-1)//2,overlaps=overlaps)
    (out/'geometry.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    if overlaps or budget<0 or not all(m['valid'] for m in checks.values()):
        raise ValueError((overlaps,budget))
    if checks['cruise_open_bus.step']['dimensions_mm']!=b['layout']['cruise_deployed']['dimensions_mm']:
        raise ValueError('outer envelope changed')
    return report

