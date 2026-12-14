import math, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
N=2**21
s=np.zeros(N+2,dtype=np.int64); s[1]=1
for n in range(2,N+2):
    s[n]= s[n//2] if n%2==0 else s[n//2]+s[n//2+1]
n=np.arange(1,N+1)
q=s[1:N+1]/s[2:N+2]; w=(6/math.pi**2)/n.astype(float)**2
o=np.argsort(q); q=q[o]; F=np.cumsum(w[o])

def mink(x):  # ?(x) for x in [0,1]
    if x<=0: return 0.0
    if x>=1: return 1.0
    r,tot,sgn,S=x,0.0,1,0
    for _ in range(60):
        a=math.floor(1/r); r=1/r-a; S+=a
        tot+=sgn*2.0**(1-S); sgn=-sgn
        if r<1e-12 or S>60: break
    return tot
def G(x): return mink(x/(1+x))

BLUE,ORANGE="#257de0","#f47230"
INK,MUTED,GRID="#1f1f1f","#6b6b6b","#e6e6e6"
plt.rcParams.update({"font.size":11,"text.color":INK,"axes.labelcolor":INK,
  "xtick.color":MUTED,"ytick.color":MUTED,"axes.edgecolor":GRID})
fig,axs=plt.subplots(1,2,figsize=(13,5.2),dpi=160)
for ax,(lo,hi,logx,title) in zip(axs,[(1/12,12,True,"Whole range (log x-axis)"),
                                      (1/3,1/2,False,"Zoom: inside (1/3, 1/2), each rescaled to 0–1")]):
    xs=np.geomspace(lo,hi,4000) if logx else np.linspace(lo,hi,4000)
    g=np.array([G(x) for x in xs])
    if logx:
        m=(q>=lo)&(q<=hi); qq=np.concatenate([[lo],q[m],[hi]])
        i0=np.searchsorted(q,lo); FF=np.concatenate([[F[i0-1]],F[m],[F[m][-1]]])
    else:
        eps=1e-12; m=(q>lo+eps)&(q<hi-eps); w_in=w[o][m]
        qq=np.concatenate([[lo],q[m],[hi]]); c=np.cumsum(w_in)/w_in.sum()
        FF=np.concatenate([[0],c,[1]])
        g=(g-G(lo+1e-9))/(G(hi-1e-9)-G(lo+1e-9))
    ax.plot(xs,g,color=ORANGE,lw=2,label="Minkowski  ?(x/(1+x))")
    ax.step(qq,FF,where="post",color=BLUE,lw=1.6,label="1/n² pushed through Calkin–Wilf")
    if logx:
        ax.set_xscale("log")
        t=[1/8,1/4,1/2,1,2,4,8]; ax.set_xticks(t)
        ax.set_xticklabels(["1/8","1/4","1/2","1","2","4","8"])
    else:
        t=[1/3,3/8,2/5,3/7,1/2]; ax.set_xticks(t); ax.set_xticklabels(["1/3","3/8","2/5","3/7","1/2"])
        ax.set_ylabel("conditional CDF")
    ax.set_xlim(lo,hi); ax.grid(True,color=GRID,lw=0.8); ax.set_axisbelow(True)
    for sp in ("top","right"): ax.spines[sp].set_visible(False)
    ax.set_title(title,loc="left",fontsize=12,color=INK)
    ax.set_xlabel("q")
axs[0].set_ylabel("P(Q ≤ q)")
axs[0].annotate("jump of 0.608\nat q = 1",xy=(1,0.55),xytext=(2.2,0.42),color=INK,fontsize=10,
   arrowprops=dict(arrowstyle="-",color=MUTED,lw=1))
axs[0].legend(loc="upper left",frameon=False)
fig.suptitle("CDF of the 1/n² distribution on ℚ⁺ vs. the Minkowski question-mark measure",
  x=0.01,ha="left",fontsize=14,color=INK)
fig.tight_layout()
out="minkowski_vs_inverse_square.png"
fig.savefig(out,facecolor="white")
print(out)
