import math, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from math import gcd
N=2**21; c=6/math.pi**2
w=c/np.arange(1,N+1,dtype=float)**2

# Calkin–Wilf: q_n = s(n)/s(n+1)
s=np.zeros(N+2,dtype=np.int64); s[1]=1
for n in range(2,N+2):
    s[n]= s[n//2] if n%2==0 else s[n//2]+s[n//2+1]
q_cw=s[1:N+1]/s[2:N+2]

# Cantor diagonals: p+q = h, p = 1..h-1, reduced only
P=[];Q=[];h=2
while len(P)<N:
    for p in range(1,h):
        if gcd(p,h-p)==1: P.append(p);Q.append(h-p)
    h+=1
P=np.array(P[:N]);Q=np.array(Q[:N]); q_c=P/Q

def stats(q,name):
    mean=(q*w).sum()/w.sum(); ml=(np.log(q)*w).sum()/w.sum()
    o=np.argsort(q);F=np.cumsum(w[o])/w.sum()
    qs={t:q[o][np.searchsorted(F,t)] for t in (.05,.25,.5,.75,.95)}
    print(f"{name}: mean={mean:.4f} E[log q]={ml:.4f} P(q<1)={w[q<1].sum():.4f} P(q=1)={w[q==1].sum():.4f} P(q>1)={w[q>1].sum():.4f}")
    print("  quantiles",{k:round(v,4) for k,v in qs.items()})
    return o,F
print("first 12 Cantor:",[f"{a}/{b}" for a,b in zip(P[:12],Q[:12])])
o1,F1=stats(q_cw,"Calkin-Wilf"); o2,F2=stats(q_c,"Cantor")
for k in (2,5,10,20,50): print(f"P(Q>{k}): CW={w[q_cw>k].sum():.3e}  Cantor={w[q_c>k].sum():.3e}")

BLUE,ORANGE="#257de0","#f47230"; INK,MUTED,GRID="#1f1f1f","#6b6b6b","#e6e6e6"
plt.rcParams.update({"font.size":11,"text.color":INK,"axes.labelcolor":INK,
  "xtick.color":MUTED,"ytick.color":MUTED,"axes.edgecolor":GRID})
fig,axs=plt.subplots(1,2,figsize=(13,5.2),dpi=160)
ax=axs[0]; lo,hi=1/12,12
for (o,F,q,col,lab) in [(o2,F2,q_c,ORANGE,"Cantor diagonals"),(o1,F1,q_cw,BLUE,"Calkin–Wilf")]:
    qq=q[o]; m=(qq>=lo)&(qq<=hi); i0=np.searchsorted(qq,lo)
    ax.step(np.r_[lo,qq[m],hi],np.r_[F[i0-1],F[m],F[m][-1]],where="post",color=col,lw=1.8,label=lab)
ax.set_xscale("log"); t=[1/8,1/4,1/2,1,2,4,8]; ax.set_xticks(t)
ax.set_xticklabels(["1/8","1/4","1/2","1","2","4","8"]); ax.set_xlim(lo,hi)
ax.set_ylabel("P(Q ≤ q)"); ax.set_title("CDF (log x-axis)",loc="left",fontsize=12)
ax.legend(loc="upper left",frameon=False)

ax=axs[1]; xs=np.geomspace(1.01,100,300)
for (q,col,lab) in [(q_c,ORANGE,"Cantor diagonals"),(q_cw,BLUE,"Calkin–Wilf")]:
    qs=np.sort(q); ws=w[np.argsort(q)]; tail=np.cumsum(ws[::-1])[::-1]
    i=np.searchsorted(qs,xs,side="right"); S=np.where(i<len(qs),tail[np.minimum(i,len(qs)-1)],0)
    m=S>1e-12; ax.step(xs[m],S[m],where="post",color=col,lw=1.8,label=lab)
ref=w[q_c>10].sum()*(xs/10)**-3
ax.plot(xs,ref,color=MUTED,lw=1,ls="--"); ax.text(40,ref[np.searchsorted(xs,40)]*1.8,"∝ q⁻³",color=MUTED)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_ylim(1e-10,1)
ax.set_xlabel("q"); ax.set_ylabel("P(Q > q)"); ax.set_title("Upper tail (log–log)",loc="left",fontsize=12)
axs[0].set_xlabel("q")
for a in axs:
    a.grid(True,color=GRID,lw=0.8); a.set_axisbelow(True)
    for sp in ("top","right"): a.spines[sp].set_visible(False)
fig.suptitle("1/n² on the integers, sent to ℚ⁺ by two different enumerations",x=0.01,ha="left",fontsize=14)
fig.tight_layout(); fig.savefig("cantor_vs_calkin_wilf.png",facecolor="white")
