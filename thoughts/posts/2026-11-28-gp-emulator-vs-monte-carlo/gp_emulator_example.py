import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from scipy.stats import qmc
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import Matern, ConstantKernel as C, WhiteKernel
from SALib.sample import sobol as sobol_sample
from SALib.analyze import sobol as sobol_analyze
import emcee, warnings; warnings.filterwarnings("ignore")
rng = np.random.default_rng(42)
OUT = "./"
LIMIT = 1500.0
NAMES = ["log10 K", "Recharge", "Cover infil. f", "log10 k_ox", "Porosity"]
LO = np.array([-7.0, 100.0, 0.05, -9.0, 0.10]); HI = np.array([-4.0, 400.0, 0.30, -7.0, 0.30])
def to_phys(U): return LO + U * (HI - LO)
def peak(P):
    logK, R, f, lkox, n = P.T
    return (2.6 + 0.8*np.log10(R*f/30.0) + 0.35*(lkox+8.0) + 0.5*np.tanh(1.5*(logK+5.5))
            + 0.25*(logK+5.5)*(f-0.175)/0.125 - 0.05*(n-0.2)/0.1)
def simulator(U): return peak(to_phys(np.atleast_2d(U)))
d = 5
U_train = qmc.LatinHypercube(d=d, optimization="random-cd", seed=1).random(50)
U_test = qmc.LatinHypercube(d=d, optimization="random-cd", seed=2).random(20)
y_train, y_test = simulator(U_train), simulator(U_test)
kern = C(1.0)*Matern(length_scale=np.ones(d), nu=2.5, length_scale_bounds=(1e-2,1e2)) + WhiteKernel(1e-6,(1e-10,1e-2))
gp = GaussianProcessRegressor(kern, normalize_y=True, n_restarts_optimizer=10, random_state=0).fit(U_train, y_train)
mu, sd = gp.predict(U_test, return_std=True)
q2 = 1 - np.sum((mu-y_test)**2)/np.sum((y_test-y_test.mean())**2)
cover = np.mean(np.abs(mu-y_test) <= 2*sd)
print(f"Q2={q2:.3f} cover={cover:.0%}")
U_mc = qmc.Sobol(d=d, seed=3).random(2**15)
print("P exceed emul", np.mean(10**gp.predict(U_mc) > LIMIT), "true", np.mean(10**simulator(U_mc) > LIMIT))
problem = {"num_vars": d, "names": NAMES, "bounds": [[0,1]]*d}
Xb = sobol_sample.sample(problem, 4096, calc_second_order=False, seed=4)
St = sobol_analyze.analyze(problem, simulator(Xb), calc_second_order=False, seed=5)
Sg = sobol_analyze.analyze(problem, gp.predict(Xb), calc_second_order=False, seed=5)
Xs = sobol_sample.sample(problem, 256, calc_second_order=False, seed=6)
dr = gp.sample_y(Xs, n_samples=150, random_state=7)
ST_d = np.array([sobol_analyze.analyze(problem, dr[:,k], calc_second_order=False, num_resamples=10, seed=k)["ST"] for k in range(150)])
for i,nm in enumerate(NAMES):
    print(f"{nm:15s} S1t={St['S1'][i]:.3f} S1g={Sg['S1'][i]:.3f} STt={St['ST'][i]:.3f} STg={Sg['ST'][i]:.3f} {np.percentile(ST_d[:,i],[5,95]).round(3)}")
NOM = np.array([np.nan, 250.0, 0.175, np.nan, 0.20]); TMAX = 15.0
def eta_time(t, logK, lkox):
    P = np.tile(NOM, (len(t),1)); P[:,0]=logK; P[:,3]=lkox
    tau = 3.0*10**(-0.5*(logK+5.5))
    return peak(P) + np.log10(1-np.exp(-t/tau)+1e-6)
TH_LO, TH_HI = np.array([-7.0,-9.0]), np.array([-4.0,-7.0])
theta_true = np.array([-5.0,-8.3])
def delta_true(t): return -0.25*(t/10.0)**2
sig_eps = 0.04; t_obs = np.arange(1,11,dtype=float)
z_obs = eta_time(t_obs,*theta_true) + delta_true(t_obs) + rng.normal(0,sig_eps,t_obs.size)
V = qmc.LatinHypercube(d=3, optimization="random-cd", seed=8).random(60)
t_v = 0.5+V[:,0]*(TMAX-0.5); th_v = TH_LO+V[:,1:]*(TH_HI-TH_LO)
y_v = np.array([eta_time(np.array([tt]),*th)[0] for tt,th in zip(t_v,th_v)])
def scale(t,th): return np.column_stack([(t-0.5)/(TMAX-0.5),(th-TH_LO)/(TH_HI-TH_LO)])
gp2 = GaussianProcessRegressor(C(1.0)*Matern(length_scale=np.ones(3),nu=2.5)+WhiteKernel(1e-6,(1e-10,1e-2)),
                               normalize_y=True, n_restarts_optimizer=10, random_state=0).fit(scale(t_v,th_v), y_v)
def kd(t1,t2,s,l): return s**2*np.exp(-0.5*(t1[:,None]-t2[None,:])**2/l**2)
pump = (-5.2,0.4)
def log_prob(p, use_delta=True):
    u1,u2,ls,ll = p
    if not (0<=u1<=1 and 0<=u2<=1): return -np.inf
    th = TH_LO+np.array([u1,u2])*(TH_HI-TH_LO)
    m,s_ = gp2.predict(scale(t_obs,np.tile(th,(t_obs.size,1))), return_std=True)
    S = np.diag(s_**2+sig_eps**2); lp = -0.5*((th[0]-pump[0])/pump[1])**2
    if use_delta:
        s,l = np.exp(ls),np.exp(ll); S = S+kd(t_obs,t_obs,s,l)
        lp += -0.5*(s/0.15)**2+ls - 0.5*((ll-np.log(5.0))/0.5)**2
    L = np.linalg.cholesky(S+1e-9*np.eye(len(S))); a = np.linalg.solve(L, z_obs-m)
    return lp-0.5*a@a-np.log(np.diag(L)).sum()
def run(use_delta):
    nw=24; p0=np.column_stack([rng.uniform(.2,.8,nw),rng.uniform(.2,.8,nw),np.log(rng.uniform(.05,.2,nw)),np.log(rng.uniform(3,8,nw))])
    sm=emcee.EnsembleSampler(nw,4,log_prob,kwargs={"use_delta":use_delta}); sm.run_mcmc(p0,6000,progress=False)
    return sm.get_chain(discard=1500,thin=10,flat=True)
ch_k, ch_n = run(True), run(False)
th_k = TH_LO+ch_k[:,:2]*(TH_HI-TH_LO); th_n = TH_LO+ch_n[:,:2]*(TH_HI-TH_LO)
for th,lab in [(th_k,"KOH"),(th_n,"noδ")]:
    print(lab, th.mean(0).round(2), np.percentile(th,[5,95],axis=0).round(2).tolist())
t_pred = np.linspace(0.5,TMAX,60)
def paths(ch,use_delta,n=300):
    out=[]
    for p in ch[rng.choice(len(ch),n,replace=False)]:
        th=TH_LO+p[:2]*(TH_HI-TH_LO); e=gp2.predict(scale(t_pred,np.tile(th,(t_pred.size,1))))
        if use_delta:
            s,l=np.exp(p[2]),np.exp(p[3]); eo,so=gp2.predict(scale(t_obs,np.tile(th,(t_obs.size,1))),return_std=True)
            K=kd(t_obs,t_obs,s,l)+np.diag(so**2+sig_eps**2); e=e+kd(t_pred,t_obs,s,l)@np.linalg.solve(K,z_obs-eo)
        out.append(e)
    return np.array(out)
pp_k, pp_n = paths(ch_k,True), paths(ch_n,False)
truth = eta_time(t_pred,*theta_true)+delta_true(t_pred)
print("t15 true",round(10**truth[-1]), "KOH",np.round(10**np.percentile(pp_k[:,-1],[5,50,95])), "noδ",np.round(10**np.percentile(pp_n[:,-1],[5,50,95])))

plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False,"figure.dpi":150})
TEAL,CORAL,GRAY = "#1f5f5b","#D85A30","#5F5E5A"
# Fig A: workflow
fig,ax=plt.subplots(figsize=(8,6.2)); ax.axis("off"); ax.set_xlim(0,10); ax.set_ylim(0,10)
def box(x,y,w,h,t1,t2,fc,ec):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0.02,rounding_size=0.15",fc=fc,ec=ec,lw=1))
    ax.text(x+w/2,y+h*0.63,t1,ha="center",va="center",fontsize=10.5,weight="bold",color="#222")
    ax.text(x+w/2,y+h*0.3,t2,ha="center",va="center",fontsize=9,color="#444")
def arr(x1,y1,x2,y2): ax.annotate("",(x2,y2),(x1,y1),arrowprops=dict(arrowstyle="-|>",color=GRAY,lw=1))
box(2.8,8.9,4.4,0.95,"Uncertain inputs","K, recharge, cover infiltration, oxidation rate, porosity","#eeeeea","#999")
box(0.3,6.9,3.8,0.95,"Direct Monte Carlo","5,000 full model runs","#fbe3d9",CORAL)
box(0.3,5.4,3.8,0.95,"≈ 140 days of compute","at 40 min per run: not feasible","#fbe3d9",CORAL)
steps=[("1. Design 50 LHS runs","≈ 33 h of compute"),("2. Fit GP emulator","cheap surrogate of the model"),
       ("3. Validate on held-out runs","poor fit → add runs, refit"),("4. Monte Carlo on emulator","100,000 samples in seconds")]
ys=[6.9,5.4,3.9,2.4]
for (a,b),y in zip(steps,ys): box(5.6,y,4.1,0.95,a,b,"#dcebe8",TEAL)
box(5.6,0.9,4.1,0.95,"P(exceedance) + Sobol","risk and its main drivers","#eeeeea","#999")
arr(4.0,8.9,2.2,7.87); arr(6.0,8.9,7.65,7.87); arr(2.2,6.9,2.2,6.37)
for y in ys: arr(7.65,y,7.65,y-0.53)
fig.tight_layout(); fig.savefig(OUT+"workflow.png",facecolor="white"); plt.close(fig)
# Fig B: random vs LHS (5 pts)
fig,ax=plt.subplots(1,2,figsize=(7.5,3.8))
r=np.random.default_rng(11); pr=np.array([[.08,.85],[.25,.92],[.15,.7],[.3,.75],[.92,.1]])
pl=qmc.LatinHypercube(d=2,seed=5).random(5)
for a,p,c,t,s in [(ax[0],pr,CORAL,"Random","clusters and gaps"),(ax[1],pl,TEAL,"Latin hypercube","one point in every row and column")]:
    for g in np.linspace(0,1,6): a.axhline(g,c="#ccc",lw=.6); a.axvline(g,c="#ccc",lw=.6)
    a.scatter(p[:,0],p[:,1],s=70,c=c,zorder=3); a.set_xlim(0,1); a.set_ylim(0,1); a.set_aspect("equal")
    a.set_xticks([]); a.set_yticks([]); a.set_title(f"{t}\n{s}",fontsize=10)
    a.set_xlabel("input 1"); a.set_ylabel("input 2")
    for sp in a.spines.values(): sp.set_visible(True)
fig.tight_layout(); fig.savefig(OUT+"lhs.png",facecolor="white"); plt.close(fig)
# Fig 1 validation
fig,ax=plt.subplots(1,2,figsize=(10,4.4))
Ptr,Pte=to_phys(U_train),to_phys(U_test)
ax[0].scatter(Ptr[:,0],Ptr[:,2],s=22,c=TEAL,label="Training (50)"); ax[0].scatter(Pte[:,0],Pte[:,2],s=26,marker="x",c=CORAL,label="Held-out (20)")
ax[0].set_xlabel("log10 K (m/s)"); ax[0].set_ylabel("Cover infiltration fraction"); ax[0].set_title("a) LHS design (2 of 5 inputs shown)",loc="left")
ax[0].legend(frameon=False,fontsize=9,loc="upper center",bbox_to_anchor=(0.5,-0.16),ncol=2)
ax[1].errorbar(y_test,mu,yerr=2*sd,fmt="o",ms=4,c=TEAL,ecolor="#9FE1CB",capsize=2)
lim=[min(y_test.min(),mu.min())-.1,max(y_test.max(),mu.max())+.1]; ax[1].plot(lim,lim,c=GRAY,lw=.8,ls="--")
ax[1].axvline(np.log10(LIMIT),c=CORAL,lw=.8); ax[1].axhline(np.log10(LIMIT),c=CORAL,lw=.8)
ax[1].set_xlabel("Simulator log10 sulfate"); ax[1].set_ylabel("Emulator mean ± 2σ"); ax[1].set_title(f"b) Held-out check: Q²={q2:.3f}, coverage={cover:.0%}",loc="left")
fig.tight_layout(); fig.savefig(OUT+"validation.png",facecolor="white"); plt.close(fig)
# Fig 2 Sobol
fig,ax=plt.subplots(figsize=(8.5,4.4)); x=np.arange(d); w=.2
ax.bar(x-1.5*w,St["S1"],w,color="#9FE1CB",label="S1 true"); ax.bar(x-.5*w,Sg["S1"],w,color=TEAL,label="S1 emulator")
ax.bar(x+.5*w,St["ST"],w,color="#F5C4B3",label="ST true"); ax.bar(x+1.5*w,Sg["ST"],w,color=CORAL,label="ST emulator")
lo,hi=np.percentile(ST_d,[5,95],axis=0); ax.errorbar(x+1.5*w,Sg["ST"],yerr=[np.clip(Sg["ST"]-lo,0,None),np.clip(hi-Sg["ST"],0,None)],fmt="none",ecolor=GRAY,capsize=3,lw=1)
ax.set_xticks(x); ax.set_xticklabels(NAMES); ax.set_ylabel("Sobol index")
ax.set_title("Sobol indices: true vs emulator (whiskers: 90% range from GP posterior draws)",loc="left",fontsize=10)
ax.legend(frameon=False,ncol=4,fontsize=8,loc="upper right"); fig.tight_layout(); fig.savefig(OUT+"sobol.png",facecolor="white"); plt.close(fig)
# Fig 3 KOH
fig,ax=plt.subplots(1,2,figsize=(10.5,4.4))
ax[0].scatter(th_n[:,0],th_n[:,1],s=3,alpha=.25,c=CORAL,label="No δ"); ax[0].scatter(th_k[:,0],th_k[:,1],s=3,alpha=.25,c=TEAL,label="KOH (with δ)")
ax[0].plot(*theta_true,marker="*",ms=14,c="k",ls="none",label="True θ"); ax[0].set_xlabel("log10 K"); ax[0].set_ylabel("log10 k_ox"); ax[0].set_title("a) Posterior of θ",loc="left")
leg=ax[0].legend(frameon=False,fontsize=9,loc="upper right")
for h in leg.legend_handles[:2]: h.set_sizes([25]); h.set_alpha(.8)
for pp,c,lab in [(pp_n,CORAL,"No δ"),(pp_k,TEAL,"KOH (with δ)")]:
    l5,m50,h95=np.percentile(10**pp,[5,50,95],axis=0); ax[1].fill_between(t_pred,l5,h95,color=c,alpha=.2,lw=0); ax[1].plot(t_pred,m50,c=c,lw=1.5,label=f"{lab} median, 90% band")
ax[1].plot(t_pred,10**truth,c="k",lw=1,ls="--",label="True system"); ax[1].scatter(t_obs,10**z_obs,c="k",s=18,zorder=5,label="Well data")
ax[1].axhline(LIMIT,c=GRAY,lw=.8,ls=":"); ax[1].text(.3,LIMIT+30,f"Limit {LIMIT:.0f} mg/L",fontsize=8,color=GRAY)
ax[1].axvspan(10.5,TMAX,color="#F1EFE8",zorder=0); ax[1].text(10.7,1350,"forecast",fontsize=8,color=GRAY); ax[1].set_ylim(150,1650)
ax[1].set_xlabel("Years since dump placement"); ax[1].set_ylabel("Sulfate at well (mg/L)"); ax[1].set_title("b) Calibrated forecast",loc="left")
ax[1].legend(frameon=False,fontsize=8,loc="center left",bbox_to_anchor=(.02,.68)); fig.tight_layout(); fig.savefig(OUT+"koh.png",facecolor="white"); plt.close(fig)
print("done")
