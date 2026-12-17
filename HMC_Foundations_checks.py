"""Independent finite checks for HMC Foundations. Run with Python 3 and NumPy."""
from itertools import product
import numpy as np

def check():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    # Grid criterion. Compare all basis products to indicator vectors.
    count = 0
    for n in range(1, 5):
        for p in range(1, 5):
            band = np.arange(-n, n+1)
            sums = np.array([sum(xs) for xs in product(band, repeat=p)])
            delta = sums[:, None] - band
            for m in range(1, (p+1)*n+4):
                exact = np.array_equal(delta % m == 0, delta == 0)
                assert exact == (m > (p+1)*n)
                count += 1
    print(count, "grid cases passed")
    for m, expected in [(4, 4j), (5, 3j)]:
        c = np.zeros(m, dtype=complex)
        c[[-1,1]] = 1
        f = m*np.fft.ifft(c)
        g = np.fft.fft(1j*abs(f)**2*f)/m
        np.testing.assert_allclose(g[[-1,0,1]], [expected,0,expected], atol=1e-12)
    a, b = 1-2j, -3+4j
    def observe(h):
        t = h + np.arange(5)*2*np.pi/5
        return np.mean((a*np.exp(2j*t)+b*np.exp(7j*t))*np.exp(-2j*t))
    np.testing.assert_allclose((observe(0)-observe(np.pi/5))/2,b)
    for k, t in [(1.,.1),(2.,2.),(.4,4.)]:
        u = k*t*(np.arange(50000)+.5)/50000
        m = np.array([np.cos(u),np.sin(u)])
        gram = t*(m@m.T)/len(u)
        np.testing.assert_allclose(np.linalg.eigvalsh(gram),
                                   t/2+np.array([-1,1])*abs(np.sin(k*t))/(2*k),
                                   atol=1e-9)
    theta = 2*np.pi*np.arange(128)/128
    f = 1+np.cos(theta)+np.sqrt(.2)*np.cos(3*theta)
    np.testing.assert_allclose(np.mean(f**2),1.6)
    print("Cubic FFT, shifted grids, exchange Gramian and mean bound passed")

if __name__ == "__main__":
    check()
