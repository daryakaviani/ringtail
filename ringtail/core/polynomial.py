import numpy as np
from typing import List, Tuple
from .config import N, Q, Q_XI, Q_NU, compute_ntt_params

class Polynomial:
    """represents a polynomial in Z_q[X]/(X^N + 1)"""
    
    def __init__(self, coeffs: np.ndarray, modulus: int, in_ntt: bool = False):
        self.coeffs = np.array(coeffs, dtype=np.int64) % modulus
        self.modulus = modulus
        self.in_ntt = in_ntt
        self.n = len(coeffs)
        
        # cache ntt parameters
        if not hasattr(Polynomial, f'_ntt_params_{modulus}'):
            psi, omega = compute_ntt_params(modulus)
            setattr(Polynomial, f'_ntt_params_{modulus}', (psi, omega))
    
    @classmethod
    def zero(cls, modulus: int) -> 'Polynomial':
        """create zero polynomial"""
        return cls(np.zeros(N, dtype=np.int64), modulus)
    
    @classmethod
    def random(cls, modulus: int, bound: int = None) -> 'Polynomial':
        """create random polynomial with coefficients in [-bound, bound]"""
        if bound is None:
            bound = modulus // 2
        coeffs = np.random.randint(-bound, bound + 1, N, dtype=np.int64)
        return cls(coeffs, modulus)
    
    def ntt(self) -> 'Polynomial':
        """apply number theoretic transform"""
        if self.in_ntt:
            return self
        
        psi, omega = getattr(Polynomial, f'_ntt_params_{self.modulus}')
        result = self._forward_ntt(self.coeffs.copy(), omega, self.modulus)
        return Polynomial(result, self.modulus, in_ntt=True)
    
    def intt(self) -> 'Polynomial':
        """apply inverse ntt"""
        if not self.in_ntt:
            return self
        
        psi, omega = getattr(Polynomial, f'_ntt_params_{self.modulus}')
        omega_inv = pow(omega, -1, self.modulus)
        n_inv = pow(self.n, -1, self.modulus)
        
        result = self._forward_ntt(self.coeffs.copy(), omega_inv, self.modulus)
        result = (result * n_inv) % self.modulus
        return Polynomial(result, self.modulus, in_ntt=False)
    
    def _forward_ntt(self, a: np.ndarray, omega: int, q: int) -> np.ndarray:
        """cooley-tukey ntt algorithm"""
        n = len(a)
        if n == 1:
            return a
        
        a = self._bit_reverse(a)
        
        # iterative ntt
        m = 1
        while m < n:
            omega_m = pow(omega, n // (2 * m), q)
            for k in range(0, n, 2 * m):
                omega_power = 1
                for j in range(m):
                    t = (omega_power * a[k + j + m]) % q
                    u = a[k + j]
                    a[k + j] = (u + t) % q
                    a[k + j + m] = (u - t) % q
                    omega_power = (omega_power * omega_m) % q
            m *= 2
        
        return a
    
    def _bit_reverse(self, a: np.ndarray) -> np.ndarray:
        """bit-reverse permutation"""
        n = len(a)
        log_n = n.bit_length() - 1
        result = a.copy()
        
        for i in range(n):
            rev = int(bin(i)[2:].zfill(log_n)[::-1], 2)
            if i < rev:
                result[i], result[rev] = result[rev], result[i]
        
        return result
    
    def mul(self, other: 'Polynomial') -> 'Polynomial':
        if self.modulus != other.modulus:
            raise ValueError("polynomials must have same modulus")
        
        # convert to ntt domain if needed
        a = self if self.in_ntt else self.ntt()
        b = other if other.in_ntt else other.ntt()
        
        # pointwise multiplication in ntt domain
        result = (a.coeffs * b.coeffs) % self.modulus
        return Polynomial(result, self.modulus, in_ntt=True)
    
    def add(self, other: 'Polynomial') -> 'Polynomial':
        """add two polynomials"""
        if self.modulus != other.modulus:
            raise ValueError("polynomials must have same modulus")
        
        if self.in_ntt != other.in_ntt:
            # convert both to coefficient form
            a = self if not self.in_ntt else self.intt()
            b = other if not other.in_ntt else other.intt()
            result = (a.coeffs + b.coeffs) % self.modulus
            return Polynomial(result, self.modulus, in_ntt=False)
        
        result = (self.coeffs + other.coeffs) % self.modulus
        return Polynomial(result, self.modulus, self.in_ntt)
    
    def sub(self, other: 'Polynomial') -> 'Polynomial':
        """subtract two polynomials"""
        if self.modulus != other.modulus:
            raise ValueError("polynomials must have same modulus")
        
        # FIXED: ensure both are in same domain
        if self.in_ntt != other.in_ntt:
            # convert both to coefficient form
            a = self if not self.in_ntt else self.intt()
            b = other if not other.in_ntt else other.intt()
            result = (a.coeffs - b.coeffs) % self.modulus
            return Polynomial(result, self.modulus, in_ntt=False)
        
        result = (self.coeffs - other.coeffs) % self.modulus
        return Polynomial(result, self.modulus, self.in_ntt)
    
    def scalar_mul(self, scalar: int) -> 'Polynomial':
        """multiply polynomial by scalar"""
        result = (self.coeffs * scalar) % self.modulus
        return Polynomial(result, self.modulus, self.in_ntt)
    
    def norm(self) -> float:
        """compute l2 norm of polynomial coefficients"""
        # convert to coefficient form if in ntt
        poly = self if not self.in_ntt else self.intt()
        
        # center coefficients around 0
        centered = poly.coeffs.copy().astype(np.float64)
        centered[centered > poly.modulus // 2] -= poly.modulus
        
        return float(np.linalg.norm(centered))
    
    def to_bytes(self) -> bytes:
        poly = self if not self.in_ntt else self.intt()
        return poly.coeffs.tobytes()
    
    @classmethod
    def from_bytes(cls, data: bytes, modulus: int) -> 'Polynomial':
        """deserialize polynomial from bytes"""
        coeffs = np.frombuffer(data, dtype=np.int64)[:N]
        return cls(coeffs, modulus)
    
    def __repr__(self):
        return f"Polynomial(n={self.n}, q={self.modulus}, ntt={self.in_ntt})"


class PolynomialVector:
    """vector of polynomials"""
    
    def __init__(self, polys: List[Polynomial]):
        self.polys = polys
        self.dim = len(polys)
        self.modulus = polys[0].modulus if polys else Q
    
    @classmethod
    def zero(cls, dim: int, modulus: int) -> 'PolynomialVector':
        """create zero vector"""
        return cls([Polynomial.zero(modulus) for _ in range(dim)])
    
    @classmethod
    def random(cls, dim: int, modulus: int, bound: int = None) -> 'PolynomialVector':
        """create random vector"""
        return cls([Polynomial.random(modulus, bound) for _ in range(dim)])
    
    def add(self, other: 'PolynomialVector') -> 'PolynomialVector':
        """add two vectors"""
        if self.dim != other.dim:
            raise ValueError("vectors must have same dimension")
        return PolynomialVector([a.add(b) for a, b in zip(self.polys, other.polys)])
    
    def scalar_mul(self, scalar: int) -> 'PolynomialVector':
        """multiply vector by scalar"""
        return PolynomialVector([p.scalar_mul(scalar) for p in self.polys])
    
    def inner_product(self, other: 'PolynomialVector') -> Polynomial:
        """compute inner product of two vectors"""
        if self.dim != other.dim:
            raise ValueError("vectors must have same dimension")
        
        result = self.polys[0].mul(other.polys[0])
        for i in range(1, self.dim):
            result = result.add(self.polys[i].mul(other.polys[i]))
        return result
    
    def norm(self) -> float:
        """compute l2 norm of vector"""
        return float(np.sqrt(sum(p.norm() ** 2 for p in self.polys)))


class PolynomialMatrix:
    """matrix of polynomials"""
    
    def __init__(self, rows: List[List[Polynomial]]):
        self.rows = rows
        self.n_rows = len(rows)
        self.n_cols = len(rows[0]) if rows else 0
        self.modulus = rows[0][0].modulus if rows and rows[0] else Q
    
    @classmethod
    def zero(cls, n_rows: int, n_cols: int, modulus: int) -> 'PolynomialMatrix':
        """create zero matrix"""
        rows = [[Polynomial.zero(modulus) for _ in range(n_cols)] for _ in range(n_rows)]
        return cls(rows)
    
    @classmethod
    def random(cls, n_rows: int, n_cols: int, modulus: int, bound: int = None) -> 'PolynomialMatrix':
        """create random matrix"""
        rows = [[Polynomial.random(modulus, bound) for _ in range(n_cols)] 
                for _ in range(n_rows)]
        return cls(rows)
    
    def mul_vector(self, vec: PolynomialVector) -> PolynomialVector:
        """multiply matrix by vector"""
        if self.n_cols != vec.dim:
            raise ValueError("incompatible dimensions")
        
        result = []
        for row in self.rows:
            row_vec = PolynomialVector(row)
            result.append(row_vec.inner_product(vec))
        return PolynomialVector(result)
    
    def add(self, other: 'PolynomialMatrix') -> 'PolynomialMatrix':
        """add two matrices"""
        if self.n_rows != other.n_rows or self.n_cols != other.n_cols:
            raise ValueError("matrices must have same dimensions")
        
        result = []
        for i in range(self.n_rows):
            row = []
            for j in range(self.n_cols):
                row.append(self.rows[i][j].add(other.rows[i][j]))
            result.append(row)
        return PolynomialMatrix(result)
    
    def get_column(self, j: int) -> PolynomialVector:
        """extract column j as vector"""
        return PolynomialVector([self.rows[i][j] for i in range(self.n_rows)])