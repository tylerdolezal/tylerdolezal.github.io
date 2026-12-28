"""Post-attempt Warren–Cowley observations on a fixed, periodic bulk lattice."""
import csv
from pathlib import Path

import numpy as np

_SHELLS = {
    'FCC': ((2**-.5, 12), (1., 6), (1.5**.5, 24)),
    'BCC': ((3**.5/2, 8), (1., 6), (2**.5, 12)),
}
HEADER = ['attempt','sweep','alpha','central_count','neighbor_fraction']


def shell_neighbors(coords, lengths, parent, lattice_a, shell):
    if parent not in _SHELLS or type(shell) is not int or not 1 <= shell <= 3:
        raise ValueError('CSRO requires an FCC/BCC neighbor shell from 1 to 3.')
    if not np.isfinite(lattice_a) or lattice_a <= 0:
        raise ValueError('Invalid bulk lattice parameter for CSRO.')
    coords=np.asarray(coords,dtype=float)
    lengths=np.asarray(lengths,dtype=float)
    if len(coords)<2 or len(coords)>8192 or coords.shape!=(len(coords),3) or lengths.shape!=(3,):
        raise ValueError('CSRO supports 2–8192 atoms in orthogonal periodic bulk.')
    ref,degree=_SHELLS[parent][shell-1]
    # A narrow shell window plus exact coordination guards against shell overlap
    # or applying a bulk metric to a structure unlike the recorded parent.
    inner,outer=lattice_a*ref*.95,lattice_a*ref*1.05
    if np.any(lengths<=2*outer):
        raise ValueError('Increase all bulk dimensions: this shell must fit within half the periodic box.')
    result=np.empty((len(coords),degree),dtype=np.int32)
    for begin in range(0,len(coords),128):
        end=min(begin+128,len(coords))
        dr=coords[begin:end,None,:]-coords[None,:,:]
        dr-=lengths*np.rint(dr/lengths)
        dist=np.einsum('ijk,ijk->ij',dr,dr)
        centers,neighbors=np.nonzero((dist>=inner*inner)&(dist<=outer*outer))
        if not np.all(np.bincount(centers,minlength=end-begin)==degree):
            raise ValueError(f'CSRO shell {shell} is not resolved for every {parent} site (expected {degree} neighbors within 5% of its reference distance).')
        result[begin:end]=neighbors.reshape(end-begin,degree)
    return result


def observe(labels, neighbors, central, neighbor):
    labels=np.asarray(labels)
    mask=labels==central
    central_count=int(np.count_nonzero(mask))
    xb=float(np.count_nonzero(labels==neighbor))/len(labels)
    if not central_count or not 0<xb<1 or central==neighbor:
        raise ValueError('CSRO requires both distinct species to be populated.')
    conditional=float(np.count_nonzero(labels[neighbors[mask]]==neighbor))/(central_count*neighbors.shape[1])
    return 1.-conditional/xb,central_count,xb


class Trace:
    def __init__(self, handler, spec):
        boxlo,boxhi,periodic=handler.state.box
        if not np.all(periodic):
            raise ValueError('CSRO requires 3D periodic bulk.')
        center,neighbor=spec.get('pair',[])
        if center==neighbor or set((center,neighbor))!=set(handler.types):
            raise ValueError('CSRO species must match the canonical swap types.')
        burn,sample=spec.get('burnInSweeps'),spec.get('sampleEverySweeps')
        attempt_stride=spec.get('sampleEveryAttempts')
        if (type(burn) is not int or burn<0 or
                (attempt_stride is None and (type(sample) is not int or sample<=0)) or
                (attempt_stride is not None and (type(attempt_stride) is not int or attempt_stride<=0))):
            raise ValueError('Invalid CSRO sampling plan.')
        self.stride=attempt_stride if attempt_stride is not None else sample*len(handler.ids)
        self.first=burn*len(handler.ids)+self.stride
        self.n=len(handler.ids)
        self.central=center
        self.neighbor=neighbor
        self.neighbors=shell_neighbors(handler.coords,boxhi-boxlo,spec.get('parent'),spec.get('latticeParameterA'),spec.get('shell'))
        self.path=Path(spec['output'])
        self.temp=self.path.with_suffix('.csv.tmp')
        self.rows=0

    def attach(self, stack):
        if self.path.exists():
            raise ValueError('CSRO output already exists.')
        self.writer=csv.writer(stack.enter_context(self.temp.open('x', newline='', encoding='utf-8')))
        self.writer.writerow(HEADER)

    def sample(self, attempt, labels):
        if attempt>=self.first and (attempt-self.first)%self.stride==0:
            a,n,x=observe(labels,self.neighbors,self.central,self.neighbor)
            self.writer.writerow([attempt,format(attempt/self.n,'.16g'),format(a,'.16g'),n,format(x,'.16g')])
            self.rows+=1

    def finish(self):
        if not self.rows:
            raise ValueError('No post-burn-in CSRO sample was recorded.')
        self.temp.replace(self.path)
