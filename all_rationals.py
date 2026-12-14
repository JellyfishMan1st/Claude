import math, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from math import gcd
M=2**20; N=2*M+1; c=6/math.pi**2
w=c/np.arange(1,N+1,dtype=float)**2

s=np.zeros(M+2,dtype=np.int64); s[1]=1
for n in range(2,M+2):
    s[n]= s[n//2] if n%2==0 else s[n//2]+s[n//2+1]
q_cw=s[1:M+1]/s[2:M+2]
P=[];Q=[];h=2
while len(P)<M:
    ps=range(1,h) if h%2==1 else range(h-1,0,-1)
    for p in ps:
        if gcd(p,h-p)==1: P.append(p);Q.append(h-p)
    h+=1
q_zz=np.array(P[:M])/np.array(Q[:M])

def interleave(qpos):          # 0, q1, -q1, q2, -q2, ...
    r=np.empty(N); r[0]=0; r[1::2]=qpos; r[2::2]=-qpos; return r
R=[(interleave(q_cw),"#257de0","Calkin–Wilf, interleaved"),
   (interleave(q_zz),"#00b894","Cantor zigzag, interleaved")]
print("first 9 (CW):",[str(round(x,3)) for x in R[0][0][:9]])
for q,_,name in R:
    o=np.argsort(q);F=np.cumsum(w[o])
    qs={t:round(float(q[o][np.searchsorted(F,t)]),3) for t in (.05,.25,.5,.75,.95)}
    print(f"{name}: P(0)={w[q==0].sum():.4f} P(>0)={w[q>0].sum():.4f} P(<0)={w[q<0].sum():.4f} "
          f"mean={(q*w).sum():+.4f} P(|Q|>10)={w[abs(q)>10].sum():.2e} quantiles={qs}")
    print("   biggest atoms:",[(round(float(q[i]),3),round(float(w[i]),4)) for i in range(7)])

INK,MUTED,GRID="#1f1f1f","#6b6b6b","#e6e6e6"
plt.rcParams.update({"font.size":11,"text.color":INK,"axes.labelcolor":INK,
  "xtick.color":MUTED,"ytick.color":MUTED,"axes.edgecolor":GRID})
fig,axs=plt.subplots(1,2,figsize=(13,5.2),dpi=160)
ax=axs[0]; lo,hi=-8,8
for q,col,lab in R:
    o=np.argsort(q); qq=q[o]; F=np.cumsum(w[o]); m=(qq>=lo)&(qq<=hi); i0=np.searchsorted(qq,lo)
    ax.step(np.r_[lo,qq[m],hi],np.r_[F[i0-1],F[m],F[m][-1]],where="post",color=col,lw=1.8,label=lab)
ax.set_xscale("asinh",linear_width=0.5); ax.set_xlim(lo,hi)
t=[-8,-4,-2,-1,-0.5,0,0.5,1,2,4,8]; ax.set_xticks(t); ax.set_xticklabels(["−8","−4","−2","−1","−½","0","½","1","2","4","8"])
ax.set_xlabel("q"); ax.set_ylabel("P(Q ≤ q)"); ax.set_title("CDF on all of ℚ (asinh x-axis)",loc="left",fontsize=12)
ax.legend(loc="upper left",frameon=False)
ax.annotate("atom of 0.608\nat 0 (n = 1)",xy=(0,0.45),xytext=(1.3,0.42),fontsize=10,
   arrowprops=dict(arrowstyle="-",color=MUTED,lw=1))

ax=axs[1]; q=R[0][0]; idx=np.arange(1,40)
pos=[(q[i],w[i]) for i in range(N) if 0<abs(q[i])<=4 and w[i]>4e-4]
for v,wt in pos:
    ax.vlines(v,0,wt,color=R[0][1],lw=2)
ax.vlines(0,0,w[0],color=MUTED,lw=2); ax.text(0.08,0.58,"0: 0.608",color=MUTED,fontsize=10)
ax.set_yscale("log"); ax.set_ylim(4e-4,1); ax.set_xlim(-4.3,4.3)
ax.set_xlabel("q"); ax.set_ylabel("probability (log scale)")
ax.set_title("Atoms, Calkin–Wilf interleaved (|q| ≤ 4, mass > 4·10⁻⁴)",loc="left",fontsize=12)
for a in axs:
    a.grid(True,color=GRID,lw=0.8); a.set_axisbelow(True)
    for sp in ("top","right"): a.spines[sp].set_visible(False)
fig.suptitle("1/n² sent to all of ℚ by interleaving: 0, q₁, −q₁, q₂, −q₂, …",x=0.01,ha="left",fontsize=14)
fig.tight_layout(); fig.savefig("all_rationals.png",facecolor="white")
