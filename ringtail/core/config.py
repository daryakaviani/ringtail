LOG_N = 10  # log2 of polynomial degree
N = 1 << LOG_N  # polynomial degree: 1024
Q = 8380417  # modulus for main ring
Q_XI = 16760833  # modulus for commitment randomness
Q_NU = 33521665  # modulus for masking


KEY_SIZE = 32  # bytes for keys
SIGMA = 1.55  # gaussian parameter for discrete gaussian sampling
BOUND_S = 1  # bound for secret key coefficients
BOUND_E = 1  # bound for error coefficients


M = 5  # number of rows in commitment matrix
D = 4  # number of columns for masking
KAPPA = 256  # hash output size in bits

# threshold parameters (will be set at runtime)
K = 3  # total number of parties (default)
THRESHOLD = 3  # threshold (default full threshold)

# derived parameters
def get_signature_bound():
    """compute bound for signature norm"""
    return int(SIGMA * (N ** 0.5) * (K + D + 1))

# ntt parameters for q
def compute_ntt_params(q):
    if q == Q:
        psi = 3925  # primitive 2n-th root of unity
        omega = pow(psi, 2, q)  # primitive n-th root
    elif q == Q_XI:
        psi = 15837  
        omega = pow(psi, 2, q)
    elif q == Q_NU:
        psi = 5656
        omega = pow(psi, 2, q)
    else:
        # generic computation (slower)
        omega = find_primitive_root(q, 2 * N)
        psi = omega
    
    return psi, omega

def find_primitive_root(q, n):
    phi = q - 1
    if phi % n != 0:
        raise ValueError(f"n={n} does not divide phi(q)={phi}")
    
    exponent = phi // n
    for g in range(2, q):
        candidate = pow(g, exponent, q)
        if pow(candidate, n, q) == 1 and pow(candidate, n // 2, q) != 1:
            return candidate
    
    raise ValueError(f"could not find primitive {n}-th root mod {q}")