"""Independent consistency audit of the exported tables; no estimator refit."""
from pathlib import Path
import hashlib,json,math,ast
import pandas as pd
import numpy as np

def verify(root=Path(__file__).resolve().parent):
    root=Path(root);r=root/'results'
    manifest=json.loads((root/'sha256.json').read_text())
    for fn,expected in manifest.items():
        assert hashlib.sha256((root/fn).read_bytes()).hexdigest()==expected,fn
    p=json.loads((r/'provenance.json').read_text())
    w=pd.read_csv(r/'window_audit.csv')
    a=pd.read_csv(r/'adjacent_overlap.csv')
    e=pd.read_csv(r/'leg_estimates.csv')
    c=pd.read_csv(r/'cycle_estimates.csv')
    f=pd.read_csv(r/'final_summary.csv')
    assert p['status']=='COMPLETE' and p['T_K']==300
    np.testing.assert_allclose(p['RT_kcalmol'],.00198720425864083*300)
    assert w.groupby('leg').size().to_dict()=={'benzene_coul':5,'benzene_vdw':16,'lysozyme_complex':30,'lysozyme_ligand':20}
    assert len(p['sources'])==len(w)==71 and not w.duplicated(['leg','state']).any()
    assert all(len(i['sha256'])==64 and i['bytes']>0 for i in p['sources'])
    np.testing.assert_array_equal(w.burn_in_frames,np.floor(w.raw_frames*.1))
    np.testing.assert_array_equal(w.post_burn_frames,w.raw_frames-w.burn_in_frames)
    np.testing.assert_array_equal(w.stride,np.ceil(w.g_proxy))
    np.testing.assert_array_equal(w.retained_frames,np.minimum(800,np.ceil(w.post_burn_frames/w.stride)))
    np.testing.assert_array_equal(w.low_sample_flag,w.retained_frames<20)
    assert (w.retained_end_ps>=w.retained_start_ps).all()
    assert len(e)==84 and not e.duplicated(['leg','fraction','direction','estimator']).any()
    assert len(c)==84 and not c.duplicated(['quantity','fraction','direction','estimator']).any()
    assert len(f)==12
    assert np.isfinite(e[['deltaG_decouple_kcalmol','statistical_SE_kcalmol']]).all().all()
    assert (e.statistical_SE_kcalmol>=0).all()
    for leg,z in w.groupby('leg'):
        n=len(z)
        for estimator in ['MBAR','BAR','TI']:
            mat=pd.read_csv(r/f'{leg}_{estimator}_deltaG_matrix.csv',index_col=0).to_numpy(float)
            sd=pd.read_csv(r/f'{leg}_{estimator}_SE_matrix.csv',index_col=0).to_numpy(float)
            assert mat.shape==sd.shape==(n,n)
            np.testing.assert_allclose(mat,-mat.T,atol=1e-9,equal_nan=True)
            np.testing.assert_allclose(np.diag(mat),0,atol=1e-9)
            row=e[(e.leg==leg)&(e.estimator==estimator)&(e.fraction==1)].iloc[0]
            se=np.sqrt((np.diag(sd,1)**2).sum()) if estimator=='BAR' else sd[0,-1]
            np.testing.assert_allclose([mat[0,-1],se],[row.deltaG_decouple_kcalmol,row.statistical_SE_kcalmol],rtol=1e-9)
            g=e[(e.leg==leg)&(e.estimator==estimator)]
            assert len(g)==7
            for rr in g.itertuples():
                assert rr.n_frames==sum(np.maximum(4,np.ceil(z.retained_frames*rr.fraction)))
                assert rr.direction in (['forward'] if rr.fraction==1 else ['forward','reverse'])
        m=np.loadtxt(r/f'{leg}_MBAR_overlap.csv',delimiter=',')
        assert m.shape==(n,n) and (m>=0).all()
        np.testing.assert_allclose(m.sum(axis=1),1,atol=1e-5)
        av=a[a.leg==leg].sort_values('state_i')
        assert len(av)==n-1
        np.testing.assert_array_equal(av.state_i,np.arange(n-1))
        np.testing.assert_array_equal(av.state_j,np.arange(1,n))
        np.testing.assert_allclose(av.forward_overlap,np.diag(m,1))
        np.testing.assert_allclose(av.reverse_overlap,np.diag(m,-1))
        np.testing.assert_array_equal(av.low_overlap_flag,np.minimum(np.diag(m,1),np.diag(m,-1))<.03)
    refs={'benzene_hydration':(-.90,.20),'lysozyme_complex_reverse':(-21.721,.089),'lysozyme_ligand_reverse':(-7.679,.080)}
    for key,g in e.groupby(['estimator','fraction','direction']):
        v=g.set_index('leg').deltaG_decouple_kcalmol
        s=g.set_index('leg').statistical_SE_kcalmol
        combos={'benzene_hydration':(-v.benzene_coul-v.benzene_vdw,np.hypot(s.benzene_coul,s.benzene_vdw)),
                'lysozyme_complex_reverse':(-v.lysozyme_complex,s.lysozyme_complex),
                'lysozyme_ligand_reverse':(-v.lysozyme_ligand,s.lysozyme_ligand),
                'lysozyme_uncorrected_cycle':(v.lysozyme_ligand-v.lysozyme_complex,np.hypot(s.lysozyme_ligand,s.lysozyme_complex))}
        g2=c[(c.estimator==key[0])&(c.fraction==key[1])&(c.direction==key[2])].set_index('quantity')
        assert set(g2.index)==set(combos)
        for k,(v,se) in combos.items():
            r0=g2.loc[k]
            np.testing.assert_allclose([v,se],[r0.value_kcalmol,r0.statistical_SE_kcalmol])
            if k in refs:
                ref,rs=refs[k]
                np.testing.assert_allclose([ref,rs,abs(v-ref)],[r0.reference_kcalmol,r0.reference_SE_kcalmol,r0.absolute_reference_error])
            else:
                assert pd.isna(r0.reference_kcalmol) and pd.isna(r0.absolute_reference_error)
    pd.testing.assert_frame_equal(c[c.fraction==1].reset_index(drop=True),f.reset_index(drop=True))
    return dict(status='PASS',files_verified=len(manifest),windows=len(w),raw_frames=int(w.raw_frames.sum()),retained_frames=int(w.retained_frames.sum()),leg_estimates=len(e),combined_estimates=len(c),low_overlap_pairs=int(a.low_overlap_flag.sum()),checks=['original output hashes','window counts and stride/cap arithmetic','subset frame budgets','full endpoint matrix and reported error consistency','MBAR overlap matrices and flags','cycle signs, uncertainty propagation, reference errors and final summary'],scope='Exported-output consistency audit only; no independent estimator refit, simulation rerun or source XVG hash re-verification.')
if __name__=='__main__':
    print(json.dumps(verify(),indent=2))
