import json
from pathlib import Path
import numpy as np
import cvxpy as cp
from scipy.special import expit, roots_legendre


def fibers(knots, eta):
    roots, weights = roots_legendre(32)
    edges = np.r_[0, np.geomspace(1e-8, .25, 32), np.arange(.5, 32.1, .25)]
    edges = edges + 1j * np.minimum(edges/2, .04)
    half = np.diff(edges)[:, None]/2
    nodes = (edges[:-1, None]+half*(1+roots)).flatten()
    measure = (half*weights).flatten()
    diagonal = np.expm1(-2j*np.outer(np.tanh(nodes), knots))/np.sinh(nodes[:, None])
    off = np.exp(-2j*np.outer(1/np.tanh(nodes), knots))/np.cosh(nodes[:, None])
    transform = np.exp(1j*np.outer(eta, nodes))*measure/np.pi
    return expit(np.pi*eta)[:, None]+(transform@diagonal).imag, transform@off/(2j)


def distant(knots, freq, scale):
    roots, weights = roots_legendre(36)
    stop = 6/np.sqrt(scale)
    edges = np.r_[0,np.geomspace(1e-9,1/scale,20),np.linspace(1/scale,stop,int(scale*stop/19)+2)[1:],stop+np.arange(10,121,10)/scale]
    edges = edges+1j*np.minimum(np.minimum(edges/2,2/scale),2/scale-(edges-stop)/2)
    half = np.diff(edges)[:,None]/2
    nodes = (edges[:-1,None]+half*(1+roots)).flatten()
    measure = (half*weights).flatten()
    off = np.exp(-2j*np.outer(1/np.tanh(nodes),knots))/np.cosh(nodes[:,None])
    return (np.exp(-1j*np.outer(freq,nodes))*measure)@off/(2j*np.pi)


def optimize(knots):
    eta = np.arange(-5000, 1501)*.02
    diagonal, off = fibers(knots, eta)
    for scale in [100,200,400,800,1600,3200,6400,12800]:
        freq = np.linspace(scale,min(16384,scale*2),int((180 if scale<=800 else 60)*np.sqrt(scale))+1)[1:]
        eta = np.r_[eta,-freq]
        off = np.vstack([off,distant(knots,freq,scale)])
        diagonal = np.vstack([diagonal,np.zeros((len(freq),len(knots)))])
    first = diagonal[:, 0]
    base = off[:, 0].conj()
    bound = cp.Variable()
    gamma = cp.Variable()
    coeff = cp.Variable(len(knots))
    budget = cp.Variable(len(knots))
    extent = 16384
    zero = (1/extent+1/extent**2)/(2*np.pi)
    tail = np.where(knots==0, zero, (np.sqrt(knots/extent)+6/extent)/(2*np.pi))
    constraints = [budget >= coeff, budget >= -coeff, budget<=127, cp.sum(budget)<=250,
                   cp.sum(coeff)>=-.036, cp.abs(gamma)+zero+tail@budget<=bound]
    indices = np.r_[np.arange(4500, 5601, 10),np.arange(0,4500,150),np.arange(6501,len(eta),250)]
    pad = np.zeros_like(eta)
    for iteration in range(14):
        lower = diagonal[indices]@coeff
        real = base.real[indices]+off.real[indices]@coeff+gamma
        imag = base.imag[indices]+off.imag[indices]@coeff
        upper = first[indices]
        cone = cp.SOC(upper+lower+2*(bound-pad[indices]), cp.vstack([upper-lower,2*real,2*imag]))
        problem = cp.Problem(cp.Minimize(bound+1e-10*cp.sum(budget)),constraints+[cone])
        problem.solve(solver='CLARABEL',tol_gap_abs=1e-11,tol_gap_rel=1e-11,tol_feas=1e-11,max_threads=1)
        values = coeff.value
        second = diagonal@values
        entry = base+off@values+gamma.value
        loss = (np.hypot(first-second,2*abs(entry))-first-second)/2
        total = abs(values.sum())
        moment = knots@abs(values)
        trial = bound.value
        det = (first+trial)*(second+trial)-abs(entry)**2
        change = np.diff(det,2)
        fourth_det = 24*((1+trial)*(2*total+4*moment/np.pi)+2*(total+moment+trial)+6*(2*total+4*moment/np.pi)+2*(abs(entry).max()+.01)*(1+total+2.5*moment)/np.pi+sum((1+total+2*moment*(1+1/order))*(1+total+2*moment*(1+1/(4-order)))/np.pi**2 for order in range(1,4)))
        pad[1:-1] = np.maximum(0,np.maximum.reduce([change,np.roll(change,1),np.roll(change,-1)])/8+fourth_det*.02**4*5/192)/np.maximum(.03,first+second+2*trial)[1:-1]
        variation = .345*(1+total)+6.35*moment+2.55*(knots**2@abs(values))
        outside = abs(eta)>=15.98
        pad[outside] = variation*.00005/np.maximum(15.98,2**np.floor(np.log2(abs(eta[outside])-.001)))+1e-8
        worst = loss+pad
        peaks = np.flatnonzero((worst>=np.roll(worst,1)) & (worst>=np.roll(worst,-1)) & (worst>bound.value-1e-7))
        print(iteration,len(indices),bound.value,worst.max(),eta[worst.argmax()],gamma.value,total,moment,sum(abs(values)),flush=True)
        indices = np.unique(np.r_[indices,peaks])
    print([(round(float(key),7),round(float(value),6)) for key,value in zip(knots,values) if abs(value)>1e-5])
    data = dict(method='regions_parity', version=2, gamma=float(gamma.value),
                regions=[dict(k=key,weight=value) for key,value in zip(knots,values) if abs(value)>1e-9])
    Path('scratch/certificate.json').write_text(json.dumps(data,indent=2)+'\n')


if __name__ == '__main__':
    optimize(np.r_[0,.00038,.0135,.014,.043,.046,.09,.094,np.linspace(.4,2,32)**2])
