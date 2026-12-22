"""Public GROMACS alchemical data reanalysis: hydration and double-decoupling legs."""
from pathlib import Path
import hashlib, json, shutil, tempfile, sys, math, os
from importlib.metadata import version
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

T=300.0
RT=0.00198720425864083*T  # kcal/mol
TRIM=.10
MAX_FRAMES=800
FRACTIONS=(.25,.50,.75,1.0)
METHODS=("MBAR","BAR","TI")
LEGS=("benzene_coul","benzene_vdw","lysozyme_complex","lysozyme_ligand")
REFERENCES={"benzene_hydration":(-.90,.20,"experimental hydration"),
            "lysozyme_complex_reverse":(-21.721,.089,"published computational leg reference"),
            "lysozyme_ligand_reverse":(-7.679,.080,"published computational leg reference")}
def state(v):
    return tuple(float(x) for x in v) if isinstance(v,(tuple,list,np.ndarray)) else (float(v),)
def file_sha(p):
    h=hashlib.sha256()
    with open(p,"rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""):h.update(b)
    return h.hexdigest()
def stride_indices(n,g,cap=MAX_FRAMES):
    assert n>0 and np.isfinite(g) and g>=1 and cap>=2
    idx=np.arange(0,n,math.ceil(g),dtype=int)
    if len(idx)>cap:idx=idx[np.linspace(0,len(idx)-1,cap,dtype=int)]
    return idx
def combine_legs(values,errors):
    """Decoupling is environment→vacuum; hydration is opposite direction."""
    v=values; e=errors
    return {
      "benzene_hydration":(-v["benzene_coul"]-v["benzene_vdw"],np.hypot(e["benzene_coul"],e["benzene_vdw"])),
      "lysozyme_complex_reverse":(-v["lysozyme_complex"],e["lysozyme_complex"]),
      "lysozyme_ligand_reverse":(-v["lysozyme_ligand"],e["lysozyme_ligand"]),
      "lysozyme_uncorrected_cycle":(v["lysozyme_ligand"]-v["lysozyme_complex"],np.hypot(e["lysozyme_ligand"],e["lysozyme_complex"]))}
def public_data():
    from alchemtest.gmx import load_benzene,load_ABFE
    b=load_benzene(); a=load_ABFE()
    legs={"benzene_coul":b.data["Coulomb"],"benzene_vdw":b.data["VDW"],
          "lysozyme_complex":a.data["complex"],"lysozyme_ligand":a.data["ligand"]}
    for k,files in legs.items():
        assert len(files)>1 and all(Path(f).is_file() for f in files),(k,files)
        print(k,len(files),"files")
    assert len(legs["benzene_coul"])==5 and len(legs["benzene_vdw"])==16
    return legs,{"benzene":str(b.DESCR),"ABFE":str(a.DESCR)}
def prepare_leg(files,leg):
    from alchemlyb.parsing.gmx import extract_u_nk,extract_dHdl
    from pymbar.timeseries import statistical_inefficiency
    prepared=[]; audit=[]; source=[]
    for fn in files:
        u=extract_u_nk(fn,T=T); d=extract_dHdl(fn,T=T)
        assert len(u)==len(d) and u.index.equals(d.index),(leg,str(fn),"u/dhdl frame mismatch")
        assert u.index.is_unique and np.isfinite(u.to_numpy()).all() and np.isfinite(d.to_numpy()).all()
        labels=[state(x) for x in u.index.droplevel(0).unique()]
        assert len(labels)==1,(leg,fn,labels)
        s=labels[0]; states=[state(x) for x in u.columns]
        assert s in states and len(states)==len(set(states))
        # Sort time; equilibrium burn-in is a prespecified first 10% of each window.
        ti=np.asarray(u.index.get_level_values(0),float)
        assert (np.diff(ti)>0).all(),(leg,fn,"nonmonotonic time")
        burn=int(len(u)*TRIM); uu=u.iloc[burn:]; dd=d.iloc[burn:]
        current=states.index(s)
        # Adjacent energy gaps, plus every nonconstant derivative as correlation proxies.
        probes=[uu.iloc[:,j].to_numpy()-uu.iloc[:,current].to_numpy()
                for j in [current-1,current+1] if 0<=j<len(states)]
        probes+= [dd.iloc[:,j].to_numpy() for j in range(dd.shape[1])]
        gs=[]
        for x in probes:
            if np.ptp(x)>1e-12:
                gs.append(float(statistical_inefficiency(x,fast=True)))
        g=max([1.]+gs)
        ids=stride_indices(len(uu),g)
        assert len(ids)>=4,(leg,fn,"too few samples after decorrelation")
        us=uu.iloc[ids].copy();ds=dd.iloc[ids].copy()
        us.attrs=u.attrs.copy();ds.attrs=d.attrs.copy()
        prepared.append((s,us,ds))
        audit.append(dict(leg=leg,state=str(s),raw_frames=len(u),burn_in_frames=burn,
                          post_burn_frames=len(uu),g_proxy=g,stride=math.ceil(g),
                          retained_frames=len(ids),retained_start_ps=float(us.index.get_level_values(0)[0]),
                          retained_end_ps=float(us.index.get_level_values(0)[-1]),
                          low_sample_flag=len(ids)<20))
        source.append(dict(leg=leg,file=Path(fn).name,bytes=Path(fn).stat().st_size,sha256=file_sha(fn)))
    prepared.sort(key=lambda x:x[0])
    keys=[s for s,_,_ in prepared]
    assert len(keys)==len(set(keys))
    # Every parsed energy matrix must evaluate every sampled state, in the same order.
    for _,u,_ in prepared:
        assert [state(c) for c in u.columns]==keys,(leg,"state/order mismatch")
    return prepared,audit,source
def subset_frames(prepared,fraction,direction):
    import alchemlyb
    us=[];ds=[]
    for _,u,d in prepared:
        n=max(4,int(np.ceil(len(u)*fraction)))
        sl=slice(0,n) if direction=="forward" else slice(-n,None)
        us.append(u.iloc[sl]);ds.append(d.iloc[sl])
    return alchemlyb.concat(us),alchemlyb.concat(ds)
def estimate(u,d,full=False):
    from alchemlyb.estimators import MBAR,BAR,TI
    results={}; details={}; overlap=None
    for name,cls,data in [("MBAR",MBAR,u),("BAR",BAR,u),("TI",TI,d)]:
        try:
            est=cls().fit(data)
            mat=est.delta_f_.to_numpy(float); err=est.d_delta_f_.to_numpy(float)
            val=float(mat[0,-1])*RT
            # BAR end-to-end uncertainty: quadrature of neighboring errors, ignoring
            # covariance of estimates that share samples. Other methods use endpoint SD.
            sd=float(np.sqrt(np.sum(np.diag(err,1)**2)) if name=="BAR" else err[0,-1])*RT
            assert np.isfinite([val,sd]).all() and sd>=0
            results[name]=(val,sd)
            if full:
                details[name]=(est.delta_f_.copy()*RT,est.d_delta_f_.copy()*RT)
                if name=="MBAR":overlap=np.asarray(est.overlap_matrix,float)
        except Exception as ex:
            raise RuntimeError(f"{name} estimator failed: {ex}") from ex
    return results,details,overlap
def run():
    sets,descriptions=public_data()
    root=Path(tempfile.mkdtemp(prefix="FreeEnergyBench_"))
    out=root/"FreeEnergyBench_outputs";res=out/"results";fig=out/"figures"
    res.mkdir(parents=True);fig.mkdir()
    rows=[];audit=[];source=[]; overlaps=[]
    for leg,files in sets.items():
        print("Preparing",leg,flush=True)
        prep,a,src=prepare_leg(files,leg);audit.extend(a);source.extend(src)
        for frac in FRACTIONS:
            for direction in (("forward",) if frac==1 else ("forward","reverse")):
                print(leg,frac,direction,flush=True)
                u,d=subset_frames(prep,frac,direction)
                vals,detail,ov=estimate(u,d,full=frac==1)
                for method,(value,unc) in vals.items():
                    rows.append(dict(leg=leg,fraction=frac,direction=direction,estimator=method,
                                     n_frames=len(u),deltaG_decouple_kcalmol=value,statistical_SE_kcalmol=unc))
                if frac==1:
                    for method,(mat,err) in detail.items():
                        mat.to_csv(res/f"{leg}_{method}_deltaG_matrix.csv")
                        err.to_csv(res/f"{leg}_{method}_SE_matrix.csv")
                    assert ov.shape==(len(prep),len(prep))
                    assert np.allclose(ov.sum(axis=1),1,atol=1e-5)
                    np.savetxt(res/f"{leg}_MBAR_overlap.csv",ov,delimiter=",")
                    for i in range(len(prep)-1):
                        overlaps.append(dict(leg=leg,state_i=i,state_j=i+1,forward_overlap=ov[i,i+1],reverse_overlap=ov[i+1,i],
                                             low_overlap_flag=min(ov[i,i+1],ov[i+1,i])<.03))
                    plt.figure(figsize=(6.4,5.3));plt.imshow(ov,vmin=0,vmax=1,cmap="viridis",interpolation="nearest")
                    plt.colorbar(label="MBAR overlap probability");plt.xlabel("Evaluated state index");plt.ylabel("Sampled state index");plt.title(leg.replace("_"," "));plt.tight_layout()
                    plt.savefig(fig/f"{leg}_overlap.png",dpi=220);plt.close()
    c=pd.DataFrame(rows);c.to_csv(res/"leg_estimates.csv",index=False)
    pd.DataFrame(audit).to_csv(res/"window_audit.csv",index=False)
    pd.DataFrame(overlaps).to_csv(res/"adjacent_overlap.csv",index=False)
    combined=[]
    for (method,frac,direction),g in c.groupby(["estimator","fraction","direction"]):
        z=g.set_index("leg")
        for quantity,(estimate_,se) in combine_legs(z.deltaG_decouple_kcalmol.to_dict(),z.statistical_SE_kcalmol.to_dict()).items():
            ref,ref_se,kind=REFERENCES.get(quantity,(np.nan,np.nan,"no reference; missing restraint correction"))
            combined.append(dict(estimator=method,fraction=frac,direction=direction,quantity=quantity,
                                 value_kcalmol=estimate_,statistical_SE_kcalmol=se,reference_kcalmol=ref,reference_SE_kcalmol=ref_se,
                                 reference_type=kind,absolute_reference_error=abs(estimate_-ref)))
    comb=pd.DataFrame(combined);comb.to_csv(res/"cycle_estimates.csv",index=False)
    f=comb[comb.fraction==1].copy();f.to_csv(res/"final_summary.csv",index=False)
    for quantity,g in comb.groupby("quantity"):
        fig1,ax=plt.subplots(figsize=(7,4.6))
        for method,group in g.groupby("estimator"):
            fw=group[group.direction=="forward"].sort_values("fraction")
            rv=pd.concat([group[group.direction=="reverse"],group[group.fraction==1]]).sort_values("fraction")
            line=ax.plot(fw.fraction*100,fw.value_kcalmol,marker="o",label=method+" forward")[0]
            ax.plot(rv.fraction*100,rv.value_kcalmol,marker=".",ls="--",color=line.get_color(),label=method+" reverse")
        if quantity in REFERENCES:
            ref,se,_=REFERENCES[quantity];ax.axhline(ref,color="black",ls=":",label="Reference");ax.axhspan(ref-se,ref+se,color="gray",alpha=.12)
        ax.set(xlabel="% of retained frames per window",ylabel="Free energy (kcal/mol)",title=quantity.replace("_"," "))
        ax.legend(fontsize=7,ncol=2);fig1.tight_layout();fig1.savefig(fig/f"{quantity}_convergence.png",dpi=220);plt.close(fig1)
    (res/"provenance.json").write_text(json.dumps(dict(status="COMPLETE",sources=source,dataset_descriptions=descriptions,
        T_K=T,RT_kcalmol=RT,initial_trim_fraction=TRIM,max_retained_frames_per_window=MAX_FRAMES,
        fractions=FRACTIONS,software={p:version(p) for p in ["alchemtest","alchemlyb","pymbar","numpy","pandas","scipy","matplotlib"]},
        python=sys.version,convention="reverse legs = - environment-to-vacuum estimates; uncorrected cycle is not standard binding free energy"),indent=2))
    (out/"sha256.json").write_text(json.dumps({str(p.relative_to(out)):file_sha(p) for p in sorted(out.rglob("*")) if p.is_file()},indent=2))
    print(f[["quantity","estimator","value_kcalmol","statistical_SE_kcalmol","absolute_reference_error"]].to_string(index=False))
    return shutil.make_archive(str(root/"FreeEnergyBench_outputs"),"zip",out)
