"""Screening tools, not validated full-scale vehicle or driver models."""
import math, random
from solver import solve, validate, MU0
G=9.80665
OPTIONS=dict(bus_V=48., driver_efficiency=.9, core_loss_W=0., auxiliary_W=0., ambient_C=25., thermal_R_K_W=3., thermal_C_J_K=100., duration_min=10., max_temp_C=80., core_limit_T=.3, voltage_utilization=.85)
BOARD=dict(total_lb=200., modules=4, area_m2=.25, air_density=1.225, air_efficiency=.65, perimeter_m=2.2, leakage_mm=2., discharge_coefficient=.65, runtime_min=10., battery_Wh_kg=180., usable_fraction=.8, target_W=3000., target_lift_per_W=.3, fixed_mass_kg=75., lift_margin=1.5)
def numbers(defaults, overrides, limits):
    if not isinstance(overrides,dict): raise ValueError('Options must be an object')
    p={k:float(overrides.get(k,v)) for k,v in defaults.items()}
    for k,v in p.items():
        lo,hi=limits[k]
        if not math.isfinite(v) or not lo<=v<=hi: raise ValueError(f'{k} must be in [{lo}, {hi}]')
    return p

def options(o=None):
    return numbers(OPTIONS,o or {},dict(bus_V=(1,1000),driver_efficiency=(.01,1),core_loss_W=(0,10000),auxiliary_W=(0,10000),ambient_C=(-50,100),thermal_R_K_W=(.001,1000),thermal_C_J_K=(.01,1e7),duration_min=(0,1440),max_temp_C=(-20,300),core_limit_T=(.01,3),voltage_utilization=(.01,1)))

def evaluate(r,o=None):
    o=options(o); m=r['metrics']; power=m['modeled_W']; load=power+o['core_loss_W']; dc=load/o['driver_efficiency']+o['auxiliary_W']; driver_loss=load*(1/o['driver_efficiency']-1)
    heat=m['copper_W']+o['core_loss_W'] # excludes external driver and plate heat
    R=o['thermal_R_K_W']; C=o['thermal_C_J_K']; tau=R*C
    temp=lambda t:o['ambient_C']+heat*R*(-math.expm1(-t/tau))
    end=temp(o['duration_min']*60); final=o['ambient_C']+heat*R
    cap=o['bus_V']*o['voltage_utilization']; voltage=m['max_coil_voltage_peak_V']; flags=[]
    if voltage>cap: flags.append('Peak winding voltage exceeds assumed H-bridge headroom')
    if m['core_peak_bound_T']>o['core_limit_T']: flags.append('Linear core field exceeds chosen saturation screening limit')
    if end>o['max_temp_C']: flags.append('Estimated winding/core lump temperature exceeds limit')
    if m['lift_N']<=0: flags.append('No positive lift')
    if m['skin_mm'] is not None and m['skin_mm']<r['settings']['mesh']*3: flags.append('Skin depth under-resolved')
    if r['settings']['gap']<2*r['settings']['mesh'] or r['settings']['plate_thickness']<3*r['settings']['mesh']: flags.append('Gap or plate under-resolved')
    return dict(dc_W=dc,dc_A=dc/o['bus_V'],driver_loss_W=driver_loss,heat_W=heat,end_C=end,steady_C=final,time_constant_s=tau,voltage_limit_V=cap,voltage_peak_V=voltage,lift_per_dc_W=m['lift_N']/dc if dc else None,flags=flags,passes_screen=not flags,thermal_curve=[dict(minutes=o['duration_min']*i/20,temp_C=temp(o['duration_min']*60*i/20)) for i in range(21)])

def board(b=None, r=None, o=None):
    b=numbers(BOARD,b or {},dict(total_lb=(1,2000),modules=(1,32),area_m2=(.001,100),air_density=(.1,2),air_efficiency=(.01,1),perimeter_m=(.01,100),leakage_mm=(0,100),discharge_coefficient=(0,1),runtime_min=(.1,1440),battery_Wh_kg=(1,1000),usable_fraction=(.01,1),target_W=(1,1e6),target_lift_per_W=(.000001,100),fixed_mass_kg=(0,1000),lift_margin=(1,5)))
    if b['modules']!=int(b['modules']): raise ValueError('Modules must be an integer')
    mass=b['total_lb']*.45359237; F=mass*G; area=b['area_m2']; rho=b['air_density']; pressure=F/area
    fan=F*math.sqrt(F/(2*rho*area))/b['air_efficiency']; flow=b['discharge_coefficient']*b['perimeter_m']*b['leakage_mm']*.001*math.sqrt(2*pressure/rho); cushion=pressure*flow/b['air_efficiency']; mag=F/b['target_lift_per_W']
    def energy(p):
        wh=p*b['runtime_min']/60/b['usable_fraction']; return dict(power_W=p,nominal_Wh=wh,battery_kg=wh/b['battery_Wh_kg'])
    # Fixed mass + battery feedback at an assumed constant lift efficiency, not a solved design.
    feedback=G*b['runtime_min']/60/(b['target_lift_per_W']*b['usable_fraction']*b['battery_Wh_kg'])
    out=dict(required_N=F,design_N=F*b['lift_margin'],module_target_N=F/b['modules'],module_design_N=F*b['lift_margin']/b['modules'],ideal_gap_B_mT=1000*math.sqrt(2*MU0*pressure),cushion_pressure_Pa=pressure,flow_m3_s=flow,air=energy(fan),cushion=energy(cushion),magnetic_target=energy(mag),budget=energy(b['target_W']),required_efficiency=F/b['target_W'],battery_feedback_fraction=feedback,self_consistent_mass_kg=b['fixed_mass_kg']/(1-feedback) if feedback<1 else None)
    if r:
        e=evaluate(r,o); m=r['metrics']; n=b['modules']; out['module_projection']=dict(lift_N=n*m['lift_N'],dc_W=n*e['dc_W'],hover_fraction=n*m['lift_N']/F,efficiency=m['lift_N']/e['dc_W'] if e['dc_W'] else None,power_if_same_efficiency_W=F/e['lift_per_dc_W'] if e['lift_per_dc_W'] and e['lift_per_dc_W']>0 else None,assembly_kg=n*r['settings']['mass'],passes_screen=e['passes_screen'])
    return out

def optimize(settings, opt=None, count=16, seed=42, objective='efficiency', refine=True):
    p=validate(settings); o=options(opt)
    if not isinstance(count,int) or not 5<=count<=40: raise ValueError('Candidate count must be 5–40')
    if objective not in ('efficiency','lift'): raise ValueError('Unknown objective')
    rng=random.Random(seed); candidates=[p.copy()]; rise=min(p['curve'],p['shoe']*.65)
    for shape in ('flat','convex','concave','asymmetric'):
        candidates.append(dict(p,shape=shape,curve=rise))
    while len(candidates)<count:
        q=dict(p,shape='custom',custom_profile=[round(rng.uniform(0,p['shoe']*.75),2) for _ in range(5)],frequency=min(5000,max(1,p['frequency'] or 100)*rng.choice([.5,1,2,4])),phase=rng.choice([45,60,90,120,150,180]))
        q['frequency']=min(5000,q['frequency']); candidates.append(q)
    def row(q):
        try:
            r=solve(q,False); e=evaluate(r,o); score=e['lift_per_dc_W'] if objective=='efficiency' else r['metrics']['lift_N']; return dict(settings=r['settings'],metrics=r['metrics'],engineering=e,score=score,warnings=r['warnings'])
        except ValueError as ex: return dict(settings=q,error=str(ex),score=None)
    rows=[row(q) for q in candidates[:count]]
    def rank(r): return (r.get('engineering',{}).get('passes_screen',False),r['score'] if r['score'] is not None else -math.inf)
    ranked=sorted(rows,key=rank,reverse=True); refined=[]
    if refine and p['mesh']>.5:
        indices=[0]+[i for i in sorted(range(len(rows)),key=lambda i:rank(rows[i]),reverse=True) if i!=0][:3]
        for i in indices:
            q=dict(rows[i]['settings'],mesh=max(.5,p['mesh']/2)); rr=row(q); rr['coarse_index']=i; coarse=rows[i].get('metrics',{}).get('lift_N'); fine=rr.get('metrics',{}).get('lift_N'); rr['lift_change_fraction']=abs(fine-coarse)/max(abs(fine),1e-30) if coarse is not None and fine is not None else None; refined.append(rr)
    return dict(objective=objective,rows=ranked,baseline=rows[0],refined=sorted(refined,key=rank,reverse=True),seed=seed)
