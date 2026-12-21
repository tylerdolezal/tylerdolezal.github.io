"""Fixed ideal parent-site canonical sampling. Site proposals are symmetric."""
import math
from collections import Counter
import numpy as np
from .engine import require, integer, number, log_acceptance

class SiteCanonical:
    header=['attempt','atom_id_1','atom_type_1_before','atom_id_2','atom_type_2_before','decision','delta_E_eV','log_alpha','ln_u','state_E_eV','site_move_family','source_site','target_site']
    def __init__(self,state,spec):
        self.state=state
        cfg=spec['site_canonical']
        require(cfg.get('schema')=='simsforge.site-canonical.v1','Invalid site permissions')
        self.ids,self.labels,self.coords=state.arrays()
        self.initial=self.labels.copy()
        self.index={int(a):i for i,a in enumerate(self.ids)}
        self.host_n=integer(cfg['host_atom_count'],'host count')
        require(self.host_n<=len(self.ids) and np.array_equal(self.ids,np.arange(1,len(self.ids)+1)), 'Site canonical requires original contiguous crystal atom IDs')
        self.allowed={f:set(integer(t,'allowed type') for t in cfg['permissions'].get(f,[])) for f in ('host','oct','tet')}
        require(all(t<=state.ntypes for v in self.allowed.values() for t in v),'Invalid permission type')
        self.host=[i for i in range(self.host_n) if self.labels[i] in self.allowed['host']]
        # Draw a fixed pair of distinct species, then one atom of each. Counts stay constant.
        self.host_types=sorted(set(int(self.labels[i]) for i in self.host))
        self.members={t:[i for i in self.host if self.labels[i]==t] for t in self.host_types}
        self.host_enabled=len(self.host_types)>=2
        self.grid=cfg.get('grid')
        self.occupancy={};self.location={};self.mobile=[];self.counts={}
        if self.grid:
            repeats=self.grid['repeats']; cell=self.grid['cell_A']; basis=self.grid['basis']
            require(len(repeats)==len(cell)==3 and all(type(n)==int and n>0 for n in repeats),'Invalid site grid repeats')
            self.repeats=repeats;self.cell=np.asarray(cell,dtype=float);self.basis=basis
            lo,hi,pbc=state.box
            require(all(pbc) and np.isfinite(self.cell).all() and np.all(self.cell>0) and np.max(abs(self.cell*repeats-(hi-lo)))<1e-7,'Site grid must match original periodic box')
            for f in ('oct','tet'):
                points=np.asarray(basis[f],dtype=float)
                require(points.ndim==2 and points.shape[1]==3 and len(points)>0 and np.isfinite(points).all() and np.all((points>=0)&(points<1)) and len(set(map(tuple,points)))==len(points),'Invalid site basis')
                self.counts[f]=math.prod(repeats)*len(points)
                for key,k in cfg['occupied'].get(f,{}).items():
                    i=self.index.get(int(key),-1)
                    require(self.host_n<=i<len(self.ids) and i not in self.location and type(k)==int and 0<=k<self.counts[f] and (f,k) not in self.occupancy,'Invalid occupied site assignment')
                    loc=(f,k);self.location[i]=loc;self.occupancy[loc]=i
                    require(np.max(abs(self.coords[i]-self.position(loc)))<1e-7,'Interstitial is not on its original ideal site; regenerate crystalLab geometry')
            require(len(self.location)==len(self.ids)-self.host_n,'Unassigned interstitial atoms')
            self.mobile=[i for i,loc in self.location.items() if int(self.labels[i]) in self.allowed[loc[0]]]
        else:
            require(self.host_n==len(self.ids),'Missing ideal interstitial site grid')
        self.mobile_set=set(self.mobile)
        self.int_enabled=bool(self.mobile)
        require(self.host_enabled or self.int_enabled,'No eligible canonical exchange or relocation')
        self.fraction=number(cfg.get('interstitial_move_fraction',.5),'interstitial move fraction')
        require(0<=self.fraction<=1 and (not(self.host_enabled and self.int_enabled) or 0<self.fraction<1),'Invalid move fraction')
        self.tallies={f:dict(attempts=0,accepted=0,rejected=0,unavailable=0) for f in ('substitutional','interstitial')}
        self.accepted=self.rejected=0
    def position(self,loc):
        f,k=loc; b=self.basis[f];q=k//len(b);nx,ny,nz=self.repeats
        cell=np.array([q%nx,q//nx%ny,q//(nx*ny)],dtype=float)
        return self.state.box[0]+(cell+b[k%len(b)])*self.cell
    def audit(self,expected):
        ids,labels,xyz=self.state.arrays()
        require(np.array_equal(ids,self.ids) and np.array_equal(labels,expected) and np.array_equal(np.bincount(labels),np.bincount(self.initial)), 'Site canonical changed atom identities or populations')
        coords=self.coords.copy()
        for i,loc in self.location.items():coords[i]=self.position(loc)
        self.state.check_positions(xyz,coords)
        self.state.audits+=1
    def move(self,i,loc):
        p=self.position(loc)
        self.state.lmp.command('set atom %d x %.17g y %.17g z %.17g'%(self.ids[i],*p))
    def trial(self,attempt,energy,ln_u,rng,temperature):
        inter=self.int_enabled and (not self.host_enabled or rng.random()<self.fraction)
        family='interstitial' if inter else 'substitutional';tally=self.tallies[family];tally['attempts']+=1
        i=j=None;src=dst=None
        if inter:
            i=rng.choice(self.mobile);src=self.location[i];t=int(self.labels[i])
            families=[f for f in ('oct','tet') if t in self.allowed[f]]
            k=rng.randrange(sum(self.counts[f] for f in families))
            for f in families:
                if k<self.counts[f]:dst=(f,k);break
                k-=self.counts[f]
            j=self.occupancy.get(dst)
            valid=src!=dst and (j is None or (self.labels[j]!=self.labels[i] and j in self.mobile_set and int(self.labels[j]) in self.allowed[src[0]]))
        else:
            a=rng.randrange(len(self.host_types));b=rng.randrange(len(self.host_types)-1);b+=b>=a
            ia=rng.randrange(len(self.members[self.host_types[a]]));ja=rng.randrange(len(self.members[self.host_types[b]]));i=self.members[self.host_types[a]][ia];j=self.members[self.host_types[b]][ja]
            valid=True
        def row(decision,delta=0,alpha=''):
            return [attempt,int(self.ids[i]),int(self.initial[i] if inter else old_i),int(self.ids[j]) if j is not None else '',int(old_j) if j is not None else 0,decision,delta,alpha,ln_u,energy,family,('%s:%d'%src) if src else '',('%s:%d'%dst) if dst else '']
        old_i=int(self.labels[i]);old_j=int(self.labels[j]) if j is not None else 0
        if not valid:
            tally['unavailable']+=1;self.rejected+=1
            return energy,row('unavailable')
        if inter:
            self.move(i,dst)
            if j is not None:self.move(j,src)
        else:self.state.swap(int(self.ids[i]),int(self.ids[j]))
        trial=self.state.score();delta=trial-energy;alpha=log_acceptance(delta,0,0,temperature)
        if ln_u<alpha:
            if inter:
                del self.occupancy[src];self.occupancy[dst]=i;self.location[i]=dst
                if j is not None:self.occupancy[src]=j;self.location[j]=src
            else:
                self.labels[i],self.labels[j]=old_j,old_i
                self.members[old_i][ia]=j
                self.members[old_j][ja]=i
            energy=trial;decision='accepted';self.accepted+=1;tally['accepted']+=1
        else:
            if inter:
                self.move(i,src)
                if j is not None:self.move(j,dst)
            else:self.state.swap(int(self.ids[i]),int(self.ids[j]))
            self.state.rejected_trial(energy);decision='rejected';self.rejected+=1;tally['rejected']+=1
        if self.state.validation:self.audit(self.labels)
        return energy,row(decision,delta,alpha)
    def finish(self,out):
        self.audit(self.labels)
        pop={str(i):int(n) for i,n in enumerate(np.bincount(self.labels,minlength=self.state.ntypes+1)) if i}
        return dict(atom_count=len(self.ids),swap_types=sorted(set(self.host_types)|{int(self.labels[i]) for i in self.mobile}),accepted_swaps=self.accepted,rejected_swaps=self.rejected,type_populations_initial=pop,type_populations_final=pop,site_canonical=True,site_permissions={f:sorted(v) for f,v in self.allowed.items()},interstitial_move_fraction=self.fraction,move_families=self.tallies,interstitial_site_counts=self.counts,interstitial_occupancy_final={f:dict(Counter(str(int(self.labels[i])) for loc,i in self.occupancy.items() if loc[0]==f)) for f in self.counts})
