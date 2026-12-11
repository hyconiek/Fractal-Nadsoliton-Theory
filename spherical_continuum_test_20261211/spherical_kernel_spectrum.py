#!/usr/bin/env python3
"""Standard-library Funk-Hecke spectrum for the spherical FIN kernel test."""
import math

def legendre(n, x):
    if n == 0:
        return 1.0
    a, b = 1.0, x
    for k in range(2, n + 1):
        a, b = b, ((2*k-1)*x*b - (k-1)*a)/k
    return b

def gauss_legendre(n):
    xs, ws = [0.0]*n, [0.0]*n
    for i in range((n+1)//2):
        z = math.cos(math.pi*(i+0.75)/(n+0.5))
        for _ in range(100):
            p0, p1 = 1.0, z
            for k in range(2, n+1):
                p0, p1 = p1, ((2*k-1)*z*p1-(k-1)*p0)/k
            pn, pnm1 = (z, 1.0) if n == 1 else (p1, p0)
            dp = n*(z*pn-pnm1)/(z*z-1.0)
            dz = pn/dp
            z -= dz
            if abs(dz) < 2e-16:
                break
        p0, p1 = 1.0, z
        for k in range(2, n+1):
            p0, p1 = p1, ((2*k-1)*z*p1-(k-1)*p0)/k
        pn, pnm1 = (z, 1.0) if n == 1 else (p1, p0)
        dp = n*(z*pn-pnm1)/(z*z-1.0)
        w = 2.0/((1.0-z*z)*dp*dp)
        xs[i], xs[n-1-i] = -z, z
        ws[i] = ws[n-1-i] = w
    return xs, ws

def spectrum(nq=2048, lmax=7):
    xs, ws = gauss_legendre(nq)
    mu = [0.0]*(lmax+1)
    for x, w in zip(xs, ws):
        theta = math.acos(x)
        d = 6.0*theta/math.pi  # explicit, underived angular identification
        kernel = math.cos(0.18575*d+0.1625)/(1.0+d**1.8)
        for ell in range(lmax+1):
            mu[ell] += 2.0*math.pi*w*kernel*legendre(ell, x)
    return mu[0], mu

if __name__ == "__main__":
    for nq in (128, 256, 512, 1024, 2048):
        mu0, mu = spectrum(nq)
        print(nq, *(f"{mu0-v:.12f}" for v in mu[:4]))
    mu0, mu = spectrum()
    print("ell multiplicity mu_l lambda_l sphere_laplacian")
    for ell, value in enumerate(mu):
        print(ell, 2*ell+1, f"{value:.12f}",
              f"{mu0-value:.12f}", ell*(ell+1))
