# Independent recomputation: dimensional states, brentq for unknowns, no import of hw2_code.
import numpy as np
from scipy.optimize import brentq
g,R=1.4,287.05; cp=g*R/(g-1); LHV=43e6
def Tz(z): return 288.15-0.00649*z
def stag(T,M): return T*(1+0.2*M*M), (1+0.2*M*M)**3.5
def comp(Tin,pr): return Tin*pr**(0.4/(1.4*0.9))           # polytropic
def turb_pr(Tin,Tout): return (Tout/Tin)**(1.4/(0.4*0.9))
def nozzle(Tt,PR): T=Tt*PR**(-0.4/1.4); return T, np.sqrt(2*cp*(Tt-T))
# --- Q1
T0=288.15; v=89e3/200
Tlf=brentq(lambda t: np.sqrt(2*cp*T0*(t-1))-v,1.0001,3)       # solve, not invert
Tt3=comp(T0,25); wc=cp*(Tt3-T0); wf=2*cp*T0*(Tlf-1)
Tt5=1800-(wc+wf)/cp; taut=Tt5/1800; pit=turb_pr(1800,Tt5)
T9,u9=nozzle(2200,25*pit); Fc=100*u9
print(f"Q1 tau_lf={Tlf:.4f} pi_lf={Tlf**3.5:.3f} tau_t={taut:.4f} pi_t={pit:.4f} T9={T9:.1f} u9={u9:.1f} Fc={Fc/1e3:.2f}kN W={(Fc+89e3)/1e3:.2f}kN m={(Fc+89e3)/9.80665:.0f}kg fanP={200*cp*T0*(Tlf-1)/1e6:.2f}MW share={wf/(wc+wf):.3f}")
fb=cp*(1800-Tt3)/LHV; fab=cp*(2200-Tt5)/LHV; print(f"   f_b={fb:.4f} f_ab={fab:.4f}")
# fan diameter: solve M from area via mass flow integral (density*velocity), not the MFP formula
def mdot(A,M): T=T0/(1+0.2*M*M); P=101325*(T/T0)**3.5; return A*P/(R*T)*M*np.sqrt(g*R*T)
A=brentq(lambda A: mdot(A,0.5)-200,0.1,10); print(f"   A={A:.4f} D={np.sqrt(4*A/np.pi):.4f} D(hub.3)={np.sqrt(4*A/np.pi/(1-.09)):.4f}")
# --- Q2a: solve z numerically from Tt2 = 288.15
z=brentq(lambda z: stag(Tz(z),0.9)[0]-288.15,0,11000); Ms=brentq(lambda M: stag(Tz(11000),M)[0]-288.15,0.5,2)
print(f"Q2a z_R(0.9)={z:.1f} T0={Tz(z):.2f} M_strat={Ms:.4f}")
T0=Tz(z)
def cycle(M,Tt3_override=None,pic=25,taut=None):
    Tt2,pr=stag(T0,M); Tt3=comp(Tt2,pic)
    Tt5=1800-(Tt3-Tt2) if taut is None else 1800*taut
    pit=turb_pr(1800,Tt5); P9r=pr*pic*pit; T9,u9=nozzle(2200,P9r); u0=M*np.sqrt(g*R*T0)
    f=(cp*(1800-Tt3)+cp*(2200-Tt5))/LHV; sp=u9-u0
    eth=(u9**2-u0**2)/2/(f*LHV); ep=2*u0/(u9+u0)
    return dict(Tt2=Tt2,Tt3=Tt3,Tt5=Tt5,taut=Tt5/1800,pit=pit,P9r=P9r,T9=T9,u9=u9,u0=u0,f=f,fb=cp*(1800-Tt3)/LHV,sp=sp,TSFC=f/sp*1e6,eth=eth,ep=ep,e0=eth*ep,pr=pr,pic=pic)
d=cycle(0.9); print("Q2c,d", {k:round(v,4) for k,v in d.items()})
# off-design: solve pi_c from turbine work = compressor work with tau_t fixed (numerical)
def off(M):
    Tt2,pr=stag(T0,M); W=1800*(1-d['taut'])
    pic=brentq(lambda p: comp(Tt2,p)-Tt2-W,1.01,200)
    c=cycle(M,pic=pic,taut=d['taut']); c['mr']=pr*pic/(d['pr']*25); c['Fr']=c['mr']*c['sp']/d['sp']; return c
for M in (0.3,0.9,1.5,2.0):
    o=off(M); r=cycle(M)
    print(f"M={M}: OD pic={o['pic']:.2f} sp={o['sp']:.1f} TSFC={o['TSFC']:.2f} eth={o['eth']:.3f} e0={o['e0']:.3f} mr={o['mr']:.3f} Fr={o['Fr']:.3f} P9r={o['P9r']:.2f} T9={o['T9']:.0f} Tt2={o['Tt2']:.1f} | RB sp={r['sp']:.1f} TSFC={r['TSFC']:.2f} f={r['f']:.4f} eth={r['eth']:.3f} ep={r['ep']:.3f} e0={r['e0']:.3f}")
Mg=np.linspace(0.05,2.2,2151)
rb=[cycle(m) for m in Mg]; od=[off(m) for m in Mg]
print("RB f range", rb[0]['f'], rb[-1]['f'], " TSFC range", rb[0]['TSFC'], rb[-1]['TSFC'], " eth peak at M=", Mg[np.argmax([c['eth'] for c in rb])])
sp=np.array([c['sp'] for c in od]); print("OD sp range", sp.min(), sp.max(), "rel", sp.min()/d['sp']-1, sp.max()/d['sp']-1)
print("max |f_OD - f_RB|", max(abs(a['f']-b['f']) for a,b in zip(od,rb)))
