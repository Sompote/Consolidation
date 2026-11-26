"""Derived (NOT source-stated) quantities for CASES.md.
Boussinesq centre-line influence factors and secant m_v / c_v per layer.
Every input below is copied from the source tables/figures cited in CASES.md;
every output is a derivation by this script and must be labelled as such."""
import math
GW = 9.81  # kN/m3

def I_circle(z, R):
    return 1 - (1/(1+(R/z)**2))**1.5

def I_rect_centre(z, B, L):
    # centre of B x L rectangle = 4 x corner of (B/2 x L/2)
    m, n = (B/2)/z, (L/2)/z
    a = 2*m*n*math.sqrt(m*m+n*n+1)/(m*m+n*n+m*m*n*n+1)
    b = (m*m+n*n+2)/(m*m+n*n+1)
    c = math.atan2(2*m*n*math.sqrt(m*m+n*n+1), (m*m+n*n+1-m*m*n*n))
    return 4*(a*b + c)/(4*math.pi)

def I_embankment_centre(z, b_half_crest, a_slope):
    # Osterberg (1957) symmetric embankment, centre line, factor of q = gamma*H
    def half(z):
        a1 = math.atan((a_slope+b_half_crest)/z) - math.atan(b_half_crest/z)
        a2 = math.atan(b_half_crest/z)
        return (1/math.pi)*(((a_slope+b_half_crest)/a_slope)*(a1+a2) - (b_half_crest/a_slope)*a2)
    return 2*half(z)

print('=== Lilla Mellosa (Vasby) undrained fill: 30x30 m base, 22.5x22.5 m top (2.5 m high, slopes 1:1.5)')
print('Chang (1981) Table 1 layers; I for uniform 30x30 m square (upper bound) and 22.5x22.5 (lower bound)')
chang = [('I',2.2),('IIa',1.6),('IIb',1.9),('IIc',1.6),('III',3.8),('IVa',0.7),('IVb',1.7)]
z0=0
for name,h in chang:
    zm=z0+h/2
    print(f'{name:4s} z_mid={zm:5.2f} m  I(30x30)={I_rect_centre(zm,30,30):.3f}  I(22.5x22.5)={I_rect_centre(zm,22.5,22.5):.3f}')
    z0+=h
# Chang Table 1 m_v (m2/t) -> 1/kPa ; c_v cm2/s -> m2/yr
print('Chang Table 1 unit conversions (m_v m2/t -> m2/MN ; c_v cm2/s -> m2/yr):')
for name,mv,cv in [('I',.050,1.7e-3),('IIa',.050,6.5e-4),('IIb',.037,2e-4),('IIc',.035,2e-4),('III',.032,5e-4),('IVa',.026,9e-4),('IVb',.028,9e-4)]:
    mv_kpa = mv/9.81  # 1 t = 9.81 kN
    print(f'{name:4s} m_v={mv_kpa*1e3:.2f} m2/MN   c_v={cv*1e-4*3.156e7:.2f} m2/yr   k=c_v*m_v*gw={cv*1e-4*mv_kpa*GW:.2e} m/s')

print()
print('=== Skå-Edeby undrained circular fill, D=35 m base (1.5 m high, slopes 1:1.5 -> top D=30.5 m), q=27 kPa')
# Larsson (1986) Fig.44 layers (digitised): top, bottom, sc', sL', M0, ML, M', k
L = [(0.0,1.0,100,None,10050,None,9.9,9.1e-10),
     (1.0,1.5,35,78,6100,352,10.5,9.1e-10),
     (1.5,3.0,23,42,3990,250,11.7,6.2e-10),
     (3.0,5.0,28,45,5040,243,12.6,4.8e-10),
     (5.0,7.0,39,60,6610,250,12.8,4.15e-10),
     (7.0,9.0,50.5,79,8650,311,12.8,4.15e-10),
     (9.0,11.0,63.5,99,10950,400,12.8,3.7e-10),
     (11.0,12.0,74,114,11840,491,12.8,3.3e-10)]
# bulk density (t/m3) read from Hansbo (1960) Fig.50 at 1 m intervals, GWL 1.0 m below surface (Larsson 1986)
rho = {0:1.43,1:1.43,2:1.46,3:1.51,4:1.52,5:1.52,6:1.58,7:1.63,8:1.62,9:1.60,10:1.70,11:1.70,12:1.70}
def sigv(z, gwl=1.0):
    s=0; u=0; step=0.01; zz=0
    while zz<z-1e-9:
        r=rho[min(int(zz),12)]
        s+=r*9.81*step; zz+=step
    u=max(0,z-gwl)*GW
    return s-u
def strain(s0,s1,sc,sL,M0,ML,Mp):
    # Larsson (1986) modulus model: M=M0 (s<sc), ML (sc<s<sL), ML+M'(s-sL) (s>sL)
    eps=0; n=2000; ds=(s1-s0)/n
    for i in range(n):
        s=s0+(i+0.5)*ds
        if s<sc or sL is None and s<sc: M=M0
        elif sL is None or s<sL: M=ML if ML else M0
        else: M=ML+Mp*(s-sL)
        eps+=ds/M
    return eps
for top,bot,sc,sL,M0,ML,Mp,k in L:
    zm=(top+bot)/2; s0=sigv(zm); I=I_circle(zm,17.5)
    for lab,dq in [('1D q=27',27.0),('Bouss.',27.0*I)]:
        e=strain(s0,s0+dq,sc,sL if sL else 1e9,M0,ML if ML else M0,Mp)
        mv=e/dq; cv=k/(mv*GW)*3.156e7
        print(f'{top:4.1f}-{bot:4.1f} m  s_v0={s0:5.1f} kPa  I={I:.3f}  [{lab:7s}] d_sigma={dq:5.1f}  eps={e*100:5.2f}%  m_v={mv*1e3:6.3f} m2/MN  c_v={cv:6.3f} m2/yr')

print()
print('=== Haarajoki 35840: crest 8 m (b=4), H=3.0 m, slopes 1:2 (a=6 m), gamma_fill=21 -> q=63 kPa')
Y = [('1',0,1,1.4,76.5,17,0.006,0.12),('2',1,2,1.4,60,17,0.009,0.21),('3a',2,3,2.9,38,14,0.033,1.33),('3b',3,4,2.9,34,14,0.033,1.33),
     ('3c',4,5,2.9,30,14,0.033,1.33),('4',5,7,2.8,24,14,0.037,0.96),('5',7,10,2.3,21,15,0.026,0.65),('6',10,12,2.2,28.5,15,0.031,1.16),
     ('7',12,15,2.2,33.5,15,0.033,1.06),('8',15,18,2.0,17,16,0.026,0.45),('9',18,22,1.4,1,17,0.009,0.10)]
zc=0; sv=0
prof=[]
for name,t,b,e0,pop,g,kap,lam in Y:
    prof.append((t,b,g))
def sv0(z):
    s=0
    for t,b,g in prof:
        if z<=t: break
        s+=(min(z,b)-t)*(g-GW)   # GWL at surface (Yildiz 2009)
    return s
for name,t,b,e0,pop,g,kap,lam in Y:
    zm=(t+b)/2; s0=sv0(zm); sp=s0+pop
    for lab,dq in [('1D q=63',63.0),('Osterb.',63.0*I_embankment_centre(zm,4.0,6.0))]:
        s1=s0+dq
        if s1<=sp: de=kap*math.log(s1/s0)
        else: de=kap*math.log(sp/s0)+lam*math.log(s1/sp)
        eps=de/(1+e0); mv=eps/dq
        print(f'{name:3s} {t:4.1f}-{b:4.1f} m s_v0={s0:5.1f} s_p={sp:5.1f} [{lab}] d_sigma={dq:5.1f} eps={eps*100:5.2f}% m_v={mv*1e3:6.3f} m2/MN')
