import math, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from math import gcd
N=2**21; c=6/math.pi**2
w=c/np.arange(1,N+1,dtype=float)**2

s=np.zeros(N+2,dtype=np.int64); s[1]=1
for n in range(2,N+2):
    s[n]= s[n//2] if n%2==0 else s[n//2]+s[n//2+1]
q_cw=s[1:N+1]/s[2:N+2]

def cantor(zigzag):
    P=[];Q=[];h=2
    while len(P)<N:
        ps=range(1,h) if (not zigzag or h%2==1) else range(h-1,0,-1)
        for p in ps:
            if gcd(p,h-p)==1: P.append(p);Q.append(h-p)
        h+=1
    return np.array(P[:N]),np.array(Q[:N])
P1,Q1=cantor(False); P2,Q2=cantor(True)
q_st=P1/Q1; q_zz=P2/Q2
print("zigzag first 14:",[f"{a}/{b}" for a,b in zip(P2[:14],Q2[:14])])

def stats(q,name):
    mean=(q*w).sum(); ml=(np.log(q)*w).sum()
    o=np.argsort(q);F=np.cumsum(w[o])
    qs={t:round(float(q[o][np.searchsorted(F,t)]),4) for t in (.05,.25,.5,.75,.95)}
    print(f"{name:12s} mean={mean:.4f} E[log q]={ml:+.4f} P(<1)={w[q<1].sum():.4f} P(>1)={w[q>1].sum():.4f} quantiles={qs}")
    print(f"{'':12s} P(Q>10)={w[q>10].sum():.3e} P(Q<1/10)={w[q<0.1].sum():.3e} P(Q>50)={w[q>50].sum():.3e} P(Q<1/50)={w[q<0.02].sum():.3e}")
    return o,F
R=[(q_cw,"#257de0","Calkin–Wilf"),(q_st,"#f47230","Cantor, straight"),(q_zz,"#00b894","Cantor, zigzag")]
OF=[stats(q,n) for q,_,n in R]

INK,MUTED,GRID="#1f1f1f","#6b6b6b","#e6e6e6"
plt.rcParams.update({"font.size":11,"text.color":INK,"axes.labelcolor":INK,
  "xtick.color":MUTED,"ytick.color":MUTED,"axes.edgecolor":GRID})
fig,axs=plt.subplots(1,2,figsize=(13,5.2),dpi=160)
ax=axs[0]; lo,hi=1/12,12
for (q,col,lab),(o,F) in zip(R,OF):
    qq=q[o]; m=(qq>=lo)&(qq<=hi); i0=np.searchsorted(qq,lo)
    ax.step(np.r_[lo,qq[m],hi],np.r_[F[i0-1],F[m],F[m][-1]],where="post",color=col,lw=1.8,label=lab)
ax.set_xscale("log"); t=[1/8,1/4,1/2,1,2,4,8]; ax.set_xticks(t)
ax.set_xticklabels(["1/8","1/4","1/2","1","2","4","8"]); ax.set_xlim(lo,hi)
ax.set_ylabel("P(Q ≤ q)"); ax.set_title("CDF (log x-axis)",loc="left",fontsize=12)
ax.legend(loc="upper left",frameon=False)

ax=axs[1]; xs=np.geomspace(1.01,100,300)
for (q,col,lab) in R:
    for side,ls in (("upper","-"),("lower",":")):
        v=q if side=="upper" else 1/q
        qs=np.sort(v); ws=w[np.argsort(v)]; tail=np.cumsum(ws[::-1])[::-1]
        i=np.searchsorted(qs,xs,side="right"); S=np.where(i<len(qs),tail[np.minimum(i,len(qs)-1)],0)
        m=S>1e-12; ax.step(xs[m],S[m],where="post",color=col,lw=1.6,ls=ls)
ax.plot([],[],color=MUTED,ls="-",label="upper tail  P(Q > x)")
ax.plot([],[],color=MUTED,ls=":",label="lower tail  P(Q < 1/x)")
ax.legend(loc="lower left",frameon=False)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_ylim(1e-10,1)
ax.set_xlabel("x"); ax.set_title("Both tails (log–log)",loc="left",fontsize=12)
axs[0].set_xlabel("q")
for a in axs:
    a.grid(True,color=GRID,lw=0.8); a.set_axisbelow(True)
    for sp in ("top","right"): a.spines[sp].set_visible(False)
fig.suptitle("1/n² sent to ℚ⁺: Calkin–Wilf vs. two Cantor enumerations",x=0.01,ha="left",fontsize=14)
fig.tight_layout(); fig.savefig("cantor_zigzag.png",facecolor="white")
