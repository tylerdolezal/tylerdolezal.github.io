"""Scalar fixed-geometry pair order, sampled from accepted MC state only."""
import csv
import math
import numpy as np

HEADER = ['attempt','family','central_type','neighbor_type','central_count',
          'neighbor_bonds','matching_bonds','reference_count','reference_population','alpha']
MAX_ROWS = 250000


class PairTrace:
    def __init__(self, handler, spec, out, stride, attempts):
        from .engine import _neighbors, FixedSites
        meta = spec.get('csro_geometry') or {}
        parent = meta.get('parent')
        a = float(meta.get('lattice_parameter') or 0)
        ratio = {'FCC': (1+2**-.5)/2, 'BCC': (1+3**.5/2)/2, 'HCP': 1.15}.get(parent)
        if ratio is None or not math.isfinite(a) or a <= 0:
            raise ValueError('A native FCC, BCC or HCP lattice parameter is required for the geometric cutoff.')
        self.cutoff = a*ratio
        self.gc = handler if isinstance(handler, FixedSites) else getattr(handler,'gc',None)
        self.host = getattr(handler,'sgc',handler)
        labels = self.gc.host_types if self.gc is not None else self.host.labels
        xyz = self.gc.host_xyz if self.gc is not None else self.host.coords
        # Decorated canonical/SGC: host positions remain fixed even if
        # interstitial sites are mobile. Never pool interstitials into host CSRO.
        declared_host = getattr(self.host,'host_n',None)
        if self.gc is None and declared_host is None:
            interstitials=meta.get('interstitials') or {}
            if interstitials.get('schema')=='simsforge.crystal-interstitials.v1':
                declared_host=interstitials.get('host_atom_count')
        if self.gc is None and declared_host is not None:
            if type(declared_host) is not int or not 0<declared_host<=len(labels):
                raise ValueError('Invalid host population for decorated crystal.')
            if not np.array_equal(self.host.ids[:declared_host],np.arange(1,declared_host+1)):
                raise ValueError('Cannot identify the original host lattice IDs.')
            labels,xyz=labels[:declared_host],xyz[:declared_host]
        self.n = len(labels)
        self.m = len(self.gc.xyz) if self.gc is not None else 0
        types = sorted(set(map(int,labels)) | set(getattr(self.host,'types',())))
        # A standalone GC handler has no substitutional move pool.
        types = [t for t in types if self.gc is None or t != self.gc.atom_type]
        self.pairs = [('host-host',i,j) for i in types for j in types if i!=j]
        if self.gc is not None:
            q = self.gc.atom_type
            self.pairs += [('interstitial-host',q,t) for t in types]
            self.pairs += [('interstitial-interstitial',q,q)]
        if not self.pairs:
            raise ValueError('No distinct host species or GC interstitial pair to observe.')
        # Bound scalar retention even when the requested cadence is extremely short.
        self.stride = max(stride, math.ceil(attempts/max(1,MAX_ROWS//len(self.pairs)-1)))
        self.attempts = attempts
        lo,hi,periodic = (self.gc if self.gc is not None else self.host).state.box
        if np.any((hi-lo)[periodic] <= 2*self.cutoff):
            raise ValueError('The pair cutoff must fit within half each periodic box length.')
        coords = np.vstack((xyz,self.gc.xyz)) if self.gc is not None else xyz
        # Position wrapping is needed for host atoms at periodic boundaries.
        coords = np.asarray(coords,dtype=float).copy()
        coords[:,periodic] = lo[periodic]+(coords[:,periodic]-lo[periodic])%(hi-lo)[periodic]
        graph = _neighbors(coords,lo,hi,periodic,self.cutoff)
        ii = np.repeat(np.arange(len(graph),dtype=np.int32),[len(x) for x in graph])
        jj = np.fromiter((j for row in graph for j in row),dtype=np.int32)
        self.edges = {}
        for family,mask in [('host-host',(ii<self.n)&(jj<self.n)),
                            ('interstitial-host',(ii>=self.n)&(jj<self.n)),
                            ('interstitial-interstitial',(ii>=self.n)&(jj>=self.n))]:
            self.edges[family]=(ii[mask],jj[mask])
        self.path = out/'csro_pairs.csv'
        self.temp = out/'csro_pairs.csv.tmp'
        self.rows=0
        self.meta={'schema':'simsforge.mc-pair-order.v1','status':'recorded','file':self.path.name,
                   'cutoff_A':self.cutoff,'geometry':meta.get('geometry'),'parent':parent,
                   'requested_every':stride,'sample_every':self.stride,'host_count':self.n,
                   'catalog_count':self.m,'pairs':[list(p) for p in self.pairs],
                   'element_by_type':spec.get('csro_elements',spec.get('element_by_type',{})),
                   'normalization':'instantaneous host species fraction or occupied catalog fraction; directed geometric bonds; self site excluded',
                   'sampling':'initial and regularly spaced post-attempt accepted states',
                   'scope':'host lattice only; decorated interstitial sublattice not recorded' if self.gc is None and self.n<len(self.host.labels) else 'host lattice and GC catalog when present'}

    def attach(self, stack):
        self.writer=csv.writer(stack.enter_context(self.temp.open('w',newline='',encoding='utf-8')))
        self.writer.writerow(HEADER)

    def sample(self, attempt):
        if attempt % self.stride:
            return
        h = self.gc.host_types if self.gc is not None else self.host.labels[:self.n]
        if self.gc is not None:
            sites = np.zeros(self.m,dtype=h.dtype)
            sites[list(self.gc.occupied)] = self.gc.atom_type
            labels = np.concatenate((h,sites))
        else:
            labels=h
        counts = np.bincount(labels)
        def count(t):
            return int(counts[t]) if t<len(counts) else 0
        for family,i,j in self.pairs:
            u,v=self.edges[family]
            mask=labels[u]==i
            bonds=int(np.count_nonzero(mask))
            matches=int(np.count_nonzero(mask & (labels[v]==j)))
            ref=count(j)
            pop=self.m if family=='interstitial-interstitial' else self.n
            alpha=1-(matches/bonds)/(ref/pop) if bonds and ref and pop else ''
            self.writer.writerow([attempt,family,i,j,count(i),bonds,matches,ref,pop,alpha])
            self.rows+=1

    def finish(self):
        self.temp.replace(self.path)
        self.meta['rows']=self.rows
        return self.meta
