"""Exact formulas, averaged over a uniformly random k-dim subspace A, k = n/2.

Works with floats, or with fractions.Fraction for exact arithmetic.
"""


def _k(n):
    if n < 2 or n % 2:
        raise ValueError("n must be an even number >= 2")
    return n // 2


def chance_valid_blind(n):
    """A string chosen without looking at A (and nonzero) lies in A: (2^k-1)/(2^n-1)."""
    return (2 ** _k(n) - 1) / (2**n - 1)


def honest(n, p):
    """One honest signature is accepted. Same value for message 0 and message 1."""
    k = _k(n)
    q = (1 - p) ** n  # no bit flipped at all
    lucky = (1 - q) * (2**k - 1) / (2**n - 1)  # flips happened but landed back in A
    return (q + lucky) * (1 - (1 / 2**k))  # and the result is not all-zero


def blind_attack(n, p):
    """Sign one message honestly, then guess any nonzero string for the other."""
    return honest(n, p) * chance_valid_blind(n)


def informed_attack(n, p):
    """As above, but only guess strings orthogonal to the first signature.

    Every string in A-perp is orthogonal to every string in A, so a valid first
    signature rules out half of all guesses. (Counts success only when the first
    signature is valid, which "both valid" requires anyway.)
    """
    k = _k(n)
    return honest(n, p) * (2**k - 1) / (2 ** (n - 1) - 1)


# ---------- Stage 2: coset tokens, and switching the all-zero rule on and off ----------
# Useful identity: (2^k-1)/(2^n-1) = 1/(2^k+1) when n = 2k.


def survives(n, p):
    """The measured string is still in the right set (A, or A-perp), with no zero rule.

    Equals 1 - (1-q) * 2^k/(2^k+1). Both factors grow with n, so this falls with n.
    """
    q = (1 - p) ** n
    return q + (1 - q) * chance_valid_blind(n)


def honest_coset(n, p, reject_zero=False):
    """Coset token |A_{s,s'}>. If zero is also rejected, the loss is only 2^-n."""
    return survives(n, p) * (1 - 1 / 2**n) if reject_zero else survives(n, p)


def honest_subspace_accept_zero(n, p):
    """Subspace token, all-zero string accepted. (Insecure: see trivial_zero_attack.)"""
    return survives(n, p)


def trivial_zero_attack():
    """Subspace token with zero accepted: submit 0...0 for both messages. Always wins."""
    return 1.0


def coset_guess_valid(n):
    """Any guess made without seeing s' lands in A-perp + s' with chance 2^k/2^n."""
    return 1 / 2 ** _k(n)


def coset_attack(n, p, reject_zero=False):
    """Coset token: sign one message honestly, then guess the other.

    Exact for EVERY guessing rule, including the orthogonality trick: the
    attacker's measured string carries no information about s'.
    """
    return honest_coset(n, p, reject_zero) * coset_guess_valid(n)


# ---------- Stage 3 ----------


def coset_optimal_attack(n):
    """Best possible chance to produce BOTH signatures from one coset token (noiseless,
    unlimited computing, no verification queries). Exact: 2/(2^k+1). See qtoken/optimal.py."""
    return 2 / (2 ** _k(n) + 1)
