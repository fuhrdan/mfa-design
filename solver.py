"""2D magnetoquasistatic harmonic finite-volume model. SI internally."""
import math
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

MU0=4e-7*np.pi
MATERIALS={'aluminum':3.5e7,'6061 aluminum':2.5e7,'copper':5.8e7,'brass':1.6e7,'acrylic':0.,'custom':0.}
DEFAULT=dict(coils=4,pitch=34.,width=24.,shoe=7.,stem_height=18.,curve=4.,shape='flat',custom_profile=[0,1,2,3,4],gap=4.,plate_thickness=4.,plate_width=180.,depth=60.,mur=100.,turns=150,current=1.,resistance=2.,frequency=100.,phase=90.,direction=1,material='6061 aluminum',conductivity=2.5e7,mesh=2.,padding=45.,mass=0.5)
BOUNDS=dict(coils=(1,8),pitch=(18,70),width=(10,50),shoe=(2,20),stem_height=(8,45),curve=(0,18),gap=(0.5,40),plate_thickness=(1,20),plate_width=(30,400),depth=(5,300),mur=(1,2000),turns=(1,1500),current=(0,15),resistance=(0,100),frequency=(0,5000),phase=(0,180),direction=(-1,1),conductivity=(0,6.5e7),mesh=(0.5,4),padding=(20,150),mass=(0.001,100))
SHAPES=['flat','convex','concave','asymmetric','custom']

def validate(settings):
    p=DEFAULT.copy(); p.update({k:v for k,v in settings.items() if k in p})
    for key,(lo,hi) in BOUNDS.items():
        v=float(p[key]);
        if not math.isfinite(v) or not lo<=v<=hi: raise ValueError(f'{key} must be between {lo} and {hi}')
        if key in ('coils','turns','direction') and v!=int(v): raise ValueError(f'{key} must be an integer')
        p[key]=int(v) if key in ('coils','turns','direction') else v
    if p['direction'] not in (-1,1): raise ValueError('Direction must be +1 or -1')
    if p['shape'] not in SHAPES or p['material'] not in MATERIALS: raise ValueError('Unknown shape or material')
    if p['width']>p['pitch']-2: raise ValueError('Pole width must be at least 2 mm smaller than coil pitch')
    if p['curve']>=p['shoe'] and p['shape']!='flat' and p['shape']!='custom': raise ValueError('Profile rise must be less than shoe thickness')
    if not isinstance(p['custom_profile'],list) or len(p['custom_profile'])!=5: raise ValueError('Custom profile needs five heights')
    p['custom_profile']=[float(v) for v in p['custom_profile']]
    if any(not math.isfinite(v) or v<0 or v>=p['shoe'] for v in p['custom_profile']):
        if p['shape']=='custom': raise ValueError('Custom heights must be nonnegative and below shoe thickness')
    return p

def profile(u,p):
    if p['shape']=='convex': return p['curve']*u**2
    if p['shape']=='concave': return p['curve']*(1-u**2)
    if p['shape']=='asymmetric': return p['curve']*(u+1)/2
    if p['shape']=='custom': return np.interp(u,np.linspace(-1,1,5),p['custom_profile'])
    return np.zeros_like(u)

def solve(settings=None, fields=True):
    p=validate(settings or {}); h=p['mesh']; omega=2*np.pi*p['frequency']; sigma_val=p['conductivity'] if p['material']=='custom' else MATERIALS[p['material']]
    # Cell-centered grid. Align plate top to a cell face and preserve symmetry in x.
    span=max((p['coils']-1)*p['pitch']+p['width'],p['plate_width'])
    nx=2*math.ceil((span/2+p['padding'])/h)
    nzlo=math.ceil((p['plate_thickness']+p['padding'])/h)
    nzhi=math.ceil((p['gap']+p['shoe']+p['stem_height']+p['padding'])/h)
    nz=nzlo+nzhi
    if nx*nz>100000: raise ValueError(f'Mesh has {nx*nz:,} cells; limit 100,000. Increase mesh spacing or reduce padding/size.')
    x=(np.arange(nx)-nx/2+.5)*h; z=(np.arange(nz)-nzlo+.5)*h
    X,Z=np.meshgrid(x,z); d=h*1e-3; dv=d*d*p['depth']*1e-3
    region=np.zeros((nz,nx),np.uint8); plate=(abs(X)<=p['plate_width']/2)&(Z<0)&(Z>=-p['plate_thickness']); region[plate]=1
    if not plate.any(): raise ValueError('Plate has no mesh cells; use a finer mesh.')
    J=np.zeros((nz,nx),complex); mu=np.ones_like(X); centers=(np.arange(p['coils'])-(p['coils']-1)/2)*p['pitch']
    coil_masks=[]
    for n,c in enumerate(centers):
        u=(X-c)/(p['width']/2); top=p['gap']+p['shoe']; stemw=p['width']*.38
        core=((abs(u)<=1)&(Z>=p['gap']+profile(np.clip(u,-1,1),p))&(Z<top))|((abs(X-c)<=stemw/2)&(Z>=top)&(Z<top+p['stem_height']))
        if not core.any(): raise ValueError('Core has no mesh cells; refine mesh.')
        mu[core]=p['mur']; region[core]=2
        winding=(Z>=top)&(Z<top+p['stem_height'])&(abs(X-c)>stemw/2)&(abs(X-c)<=p['width']/2)
        left=winding&(X<c); right=winding&(X>c)
        if not left.any() or not right.any(): raise ValueError('Winding has no mesh cells; refine mesh.')
        region[left]=3; region[right]=4
        amp=p['turns']*p['current']*np.exp(-1j*p['direction']*n*np.deg2rad(p['phase'])) if omega else p['turns']*p['current']+0j
        J[left]+=amp/(left.sum()*d*d); J[right]-=amp/(right.sum()*d*d)
        coil_masks.append((left,right))
    sig=np.where(plate,sigma_val,0.); nu=1/mu
    # -div(nu grad A)+j omega mu0 sigma A = mu0 J. Scale by h^2.
    ids=np.arange(nx*nz).reshape(nz,nx); diag=(1j*omega*MU0*sig*d*d).astype(complex)
    rows=[]; cols=[]; vals=[]
    for a,b,na,nb,da,db in [(ids[:,:-1],ids[:,1:],nu[:,:-1],nu[:,1:],diag[:,:-1],diag[:,1:]),(ids[:-1,:],ids[1:,:],nu[:-1,:],nu[1:,:],diag[:-1,:],diag[1:,:])]:
        g=2*na*nb/(na+nb); da+=g; db+=g
        rows.extend([a.ravel(),b.ravel()]); cols.extend([b.ravel(),a.ravel()]); vals.extend([-g.ravel(),-g.ravel()])
    # Homogeneous A=0 at outer boundary, half-cell distance.
    diag[0,:]+=2*nu[0,:]; diag[-1,:]+=2*nu[-1,:]; diag[:,0]+=2*nu[:,0]; diag[:,-1]+=2*nu[:,-1]
    rows.append(ids.ravel()); cols.append(ids.ravel()); vals.append(diag.ravel())
    M=coo_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(nx*nz,nx*nz)).tocsc()
    lu=splu(M); rhs=(MU0*J*d*d).ravel(); A=lu.solve(rhs).reshape(nz,nx)
    meanA=0j
    if omega and sigma_val:
        # Isolated plate: zero total longitudinal eddy current. Solve scalar
        # electric-field correction by Schur complement (two linear solves).
        v=lu.solve((1j*omega*MU0*sig*d*d).ravel()).reshape(nz,nx)
        meanA=A[plate].mean()/(1-v[plate].mean()); A+=v*meanA
    Jeddy=-1j*omega*sig*(A-meanA)
    az,ax=np.gradient(A,d,d,edge_order=2); Bx=-az; Bz=ax
    factor=.5 if omega else 1.
    # Lorentz force on nonmagnetic plate; equal/opposite assembly estimate.
    fx_plate=factor*np.real(Jeddy*np.conj(Bz)); fz_plate=-factor*np.real(Jeddy*np.conj(Bx))
    thrust=-float(fx_plate.sum()*dv); lift=-float(fz_plate.sum()*dv)
    plate_loss=float(factor*sigma_val*np.sum(np.abs(omega*(A[plate]-meanA))**2)*dv)
    copper=float(factor*p['coils']*p['current']**2*p['resistance']); power=plate_loss+copper
    input_em=float(-factor*omega*np.imag(np.sum(np.conj(J)*A)*dv))
    # A separate algebraic residual, including the floating plate correction.
    residual=np.linalg.norm(M@A.ravel()-rhs-(1j*omega*MU0*sig*d*d*meanA).ravel())/max(np.linalg.norm(rhs),1e-30)
    Bpeak=np.sqrt(abs(Bx)**2+abs(Bz)**2); B=Bpeak*math.sqrt(factor)
    core_peak=float(Bpeak[region==2].max()); skin=math.sqrt(2/(omega*MU0*sigma_val))*1000 if omega and sigma_val else None
    warnings=['2D stationary, linear material model; finite-depth return paths, saturation, core/driver losses and moving vehicle dynamics are not modeled.']
    if p['gap']/h<2: warnings.append('Air gap spans fewer than 2 cells; refine mesh before interpreting force.')
    if p['plate_thickness']/h<3: warnings.append('Plate thickness spans fewer than 3 cells; refine mesh.')
    if skin is not None and skin/h<3: warnings.append('Skin depth spans fewer than 3 cells; high-frequency result may be inaccurate.')
    if p['shape']!='flat' and h>max(p['curve']/3,.5) and p['shape']!='custom': warnings.append('Curved shoe is stair-stepped on this mesh; refine for geometry comparisons.')
    if core_peak>.3: warnings.append('Core peak field exceeds 0.3 T; many ferrites saturate near this level. Linear result may overestimate performance.')
    if p['padding']<span/3: warnings.append('Outer boundary may influence force. Repeat with increased padding.')
    if p['frequency']==0: warnings.append('DC excitation gives no steady eddy-current lift on a stationary nonmagnetic plate.')
    if not sigma_val: warnings.append('Nonconductive control: induced current and plate reaction are zero.')
    if power==0: warnings.append('Zero modeled power: efficiency is undefined.')
    m=dict(lift_N=lift,thrust_N=thrust,plate_W=plate_loss,copper_W=copper,modeled_W=power,lift_per_W=lift/power if power else None,thrust_per_W=thrust/power if power else None,equivalent_g=lift/9.80665*1000,weight_ratio=lift/(p['mass']*9.80665),max_B_mT=float(B.max()*1000),core_peak_bound_T=core_peak,skin_mm=skin,mesh_cells=nx*nz,residual=float(residual),energy_error_W=input_em-plate_loss,net_plate_current_A=float(abs(Jeddy.sum()*d*d)),actual_plate_thickness_mm=float(np.unique(Z[plate]).size*h),coil_peak_A=p['current'])
    # Flux linkage of each impressed winding, using the same source basis as the PDE.
    # Phase convention exp(+j omega t), peak phasors. Includes mutual coupling.
    coils=[]
    for n,(left,right) in enumerate(coil_masks):
        i=p['current']*np.exp(-1j*p['direction']*n*np.deg2rad(p['phase'])) if omega else complex(p['current'])
        linkage=p['turns']*p['depth']*1e-3*(A[left].mean()-A[right].mean())
        v=p['resistance']*i+1j*omega*linkage
        apparent=factor*abs(v)*abs(i); complex_power=factor*v*np.conj(i)
        coils.append(dict(index=n+1,current_peak_A=float(abs(i)),voltage_peak_V=float(abs(v)),voltage_rms_V=float(abs(v)*math.sqrt(factor)),voltage_phase_deg=float(np.angle(v,deg=True)),flux_linkage_Wb_turn=float(abs(linkage)),real_W=float(complex_power.real),reactive_var=float(complex_power.imag),apparent_VA=float(apparent)))
    m.update(max_coil_voltage_peak_V=max(c['voltage_peak_V'] for c in coils),total_apparent_VA=sum(c['apparent_VA'] for c in coils),total_reactive_var=sum(c['reactive_var'] for c in coils),terminal_real_W=sum(c['real_W'] for c in coils),terminal_energy_error_W=sum(c['real_W'] for c in coils)-power)
    out=dict(settings=p,metrics=m,warnings=warnings,coils=coils)
    if fields:
        # Retain full resolution, compact rounded JSON for local UI.
        def arr(a): return np.asarray(a,dtype=np.float32).round(6).ravel().tolist()
        out['field']=dict(nx=nx,nz=nz,x_min=float(x[0]-h/2),z_min=float(z[0]-h/2),h=h,region=region.ravel().tolist(),B_mT=arr(B*1000),J_kA_m2=arr(abs(Jeddy)*math.sqrt(factor)/1000),Bx_re=arr(Bx.real*1000),Bx_im=arr(Bx.imag*1000),Bz_re=arr(Bz.real*1000),Bz_im=arr(Bz.imag*1000),A_re=arr(A.real*1e6),A_im=arr(A.imag*1e6),J_re=arr(Jeddy.real/1000),J_im=arr(Jeddy.imag/1000),source_re=arr(J.real/1000),source_im=arr(J.imag/1000))
    return out
