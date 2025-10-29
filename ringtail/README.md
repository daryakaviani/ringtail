# ringtail/README.md

# Ringtail Python Implementation

A Python implementation of the **Ringtail** (https://github.com/daryakaviani/ringtail) threshold signature:

> **Ringtail: Practical Two-Round Threshold Signatures from Learning with Errors**  
> Cecilia Boschini, Darya Kaviani, Russell W. F. Lai, Giulio Malavolta, Akira Takahashi, Mehdi Tibouchi  
> *IEEE Symposium on Security and Privacy 2025*  
> [ePrint 2024/1113](https://eprint.iacr.org/2024/1113)

This implementation provides a complete, modular Python codebase suitable for research and experimentation.

⚠️ **WARNING**: This is an **academic proof-of-concept** implementation and has **NOT** been audited for production use. Do not use in production systems without thorough security review.

## Codebase Structure
```
ringtail/
├── core/
│   ├── config.py        # protocol parameters and configuration
│   ├── polynomial.py    # polynomial ring arithmetic with ntt
│   └── party.py         # party logic and signing protocol
├── primitives/
│   ├── hash.py          # hash functions, macs, prfs
│   ├── sampling.py      # discrete gaussian sampling
│   └── shamir.py        # shamir secret sharing
├── utils/
│   └── helpers.py       # utility functions
├── networking/
│   └── network.py       # p2p networking (simplified)
├── main.py              # entry point
└── __init__.py
```

## Usage

### Local Simulation

Run a local simulation with multiple parties on a single machine:
```bash
python -m ringtail.main local <num_parties> <iterations>
```

Example:
```bash
# run with 5 parties, 10 signing iterations
python -m ringtail.main local 5 10
```

### Programmatic Usage
```python
from ringtail.core.party import KeyGeneration, Party, verify_signature
from ringtail.utils.helpers import aggregate_signature_shares

# generate keys for 5 parties with threshold 3
num_parties, threshold = 5, 3
public_matrix, public_key, secret_shares = KeyGeneration.generate_keys(
    num_parties, threshold
)

# create parties
parties = [
    Party(i, secret_shares[i], num_parties, threshold)
    for i in range(num_parties)
]

# signing subset (any 3 parties)
subset = [0, 1, 2]
sid, prf_key = 1, b"shared_prf_key"

# round 1: offline phase
commitments = {}
for i in subset:
    D_i, _ = parties[i].sign_round1(public_matrix, sid, prf_key, subset)
    commitments[i] = D_i

# round 2: online phase
message = b"message to sign"
signature_shares = []
for i in subset:
    z_i = parties[i].sign_round2(
        message, public_key, public_matrix, commitments, subset, prf_key
    )
    signature_shares.append(z_i)

# aggregate and verify
z = aggregate_signature_shares(signature_shares)
# (simplified: full implementation includes challenge computation)
```



## License

This implementation is provided under the **Apache 2.0 License**, consistent with the original Ringtail implementation.

