import numpy as np
from typing import Tuple
from ..core.polynomial import Polynomial, PolynomialVector
from ..core.config import N, SIGMA

class DiscreteGaussianSampler:
    """sampler for discrete gaussian distribution"""
    
    def __init__(self, sigma: float = SIGMA):
        self.sigma = sigma
        self.tail_bound = int(6 * sigma)  # sample from [-tail_bound, tail_bound]
    
    def sample_poly(self, modulus: int) -> Polynomial:
        """sample a polynomial with discrete gaussian coefficients"""
        coeffs = np.zeros(N, dtype=np.int64)
        
        for i in range(N):
            coeffs[i] = self._sample_discrete_gaussian()
        
        return Polynomial(coeffs, modulus)
    
    def sample_vector(self, dim: int, modulus: int) -> PolynomialVector:
        """sample a vector of polynomials with discrete gaussian coefficients"""
        polys = [self.sample_poly(modulus) for _ in range(dim)]
        return PolynomialVector(polys)
    
    def _sample_discrete_gaussian(self) -> int:
        while True:
            x = np.random.normal(0, self.sigma)
            z = int(np.round(x))
            accept_prob = np.exp(-np.pi * ((x - z) ** 2) / (self.sigma ** 2))
            if np.random.random() < accept_prob and abs(z) <= self.tail_bound:
                return z


def sample_uniform_poly(modulus: int) -> Polynomial:
    """sample a uniform random polynomial"""
    coeffs = np.random.randint(0, modulus, N, dtype=np.int64)
    return Polynomial(coeffs, modulus)


def sample_ternary_poly(modulus: int) -> Polynomial:
    """sample a polynomial with coefficients in {-1, 0, 1}"""
    coeffs = np.random.randint(-1, 2, N, dtype=np.int64)
    return Polynomial(coeffs, modulus)


def sample_bounded_poly(modulus: int, bound: int) -> Polynomial:
    """sample polynomial with coefficients in [-bound, bound]"""
    coeffs = np.random.randint(-bound, bound + 1, N, dtype=np.int64)
    return Polynomial(coeffs, modulus)