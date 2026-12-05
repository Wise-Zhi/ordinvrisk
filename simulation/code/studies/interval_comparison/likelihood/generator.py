"""Independent probit generator; categories 1..6, arbitrary item parameters.

Accepts item-specific thresholds and focal residual variances.

"""
import numpy as np

def draw(parameters,rng,n,focal):
    lam=np.asarray(parameters['lambda'])
    tau=np.asarray(parameters['tau'])
    theta=np.asarray(parameters['theta_f']) if focal else np.ones(len(lam))
    alpha=parameters['alpha'] if focal else 0.
    psi=parameters.get('psi',1.) if focal else 1.
    eta=rng.normal(alpha,np.sqrt(psi),size=(n,1))
    residual=rng.normal(size=(n,len(lam)))*np.sqrt(theta)
    latent=eta*lam+residual
    return 1+(latent[:,:,None]>tau[None,:,:]).sum(axis=2)
