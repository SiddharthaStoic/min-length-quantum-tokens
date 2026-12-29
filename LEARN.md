# Learn it from zero

## Stage 1: the baseline

### The idea in one paragraph
A normal digital key can be copied and used twice. This quantum key cannot be reliably used twice, because using it means measuring it, and measuring destroys it. You can sign "0" or "1" with it. The question is how many qubits the key should have when the hardware makes mistakes.

### Words you need
- **Bit string**: a row of 0s and 1s, such as `1100`.
- **XOR (+)**: add bit by bit, with 1+1=0. So `1100 + 0110 = 1010`.
- **Subspace A**: a set of strings where XORing any two members gives another member. It always contains the all-zero string. With dimension k it has 2^k members.
- **Orthogonal**: two strings are orthogonal if they both have a 1 in an even number of the same places.
- **A-perp**: all strings orthogonal to every member of A. With k = n/2 it is the same size as A.
- **Superposition**: the token |A> holds all members of A at once with equal weight. Measuring gives one of them at random, and the rest are gone.
- **H (Hadamard gate)**: changes which question a measurement asks. Applying H to every qubit turns |A> into |A-perp>. Strings outside A-perp get equal plus and minus contributions, which cancel.

### Tiny worked example: n = 4, k = 2
Take A = {0000, 1100, 0110, 1010}. Then A-perp = {0000, 1110, 0001, 1111}.
Check one pair: `1110` and `1100` share two 1s, which is even, so they are orthogonal.

- **Sign 0**: measure. You get one of the four members of A, 25% each. Three are nonzero, so this works 75% of the time.
- **Sign 1**: apply H to all qubits, then measure. You get one of the four members of A-perp, and again 75% are nonzero.
- **Try to sign both**: suppose you measured `1100`. The token is now just `1100`. Applying H and measuring gives a completely random 4-bit string. Only 3 of the 16 strings are valid.

### The honest formula, piece by piece
    honest(n,p) = [ q + (1-q) * (2^k-1)/(2^n-1) ] * (1 - 1/2^k),   q = (1-p)^n

1. `q` is the chance that no bit flips. All n bits must survive.
2. `(1-q) * (2^k-1)/(2^n-1)` is the lucky case. Some bits flipped, but the result is still in A. This happens exactly when the flip pattern is itself a member of A. There are 2^k-1 nonzero members among 2^n-1 nonzero strings, and A is random.
3. `(1 - 1/2^k)` is the chance that the result is not all-zero.

For n=4, p=0.02:
- q = 0.98^4 = 0.92237
- lucky part = 0.07763 * 3/15 = 0.01553
- total = (0.92237 + 0.01553) * 3/4 = **0.7034, or 70.3%**

### Why there is a peak
Two effects pull in opposite directions. A longer key has more bits that can flip, so step 1 falls. A longer key is less likely to give the all-zero string, so step 3 rises. At p=0.02, n=8 is the best balance.

The peak is not always at 8:

| noise p | best n | honest success there |
|---|---|---|
| 0.005 | 12 | 92.8% |
| 0.01 | 10 | 87.9% |
| 0.02 | 8 | 80.6% |
| 0.05 | 6 | 66.9% |
| 0.1 | 4 | 54.4% |

The rising part of the curve comes from step 3, the all-zero rule. That supports your suspicion that the peak is an artefact. Stage 2 tests it.

### The simple attack, and a better version
**Blind**: sign 0 honestly, then guess any nonzero string for message 1. The guess is valid with chance (2^k-1)/(2^n-1).

**Informed**: you already hold a string `a` from A. Every valid answer for message 1 must be orthogonal to `a`, so skip every string that is not. That leaves 2^(n-1)-1 candidates instead of 2^n-1, which makes the attack about twice as good for free.

In the n=4 example, holding `1100`, the blind attacker has 3 chances in 15 and the informed attacker has 3 in 7.

At p=0.02, the chance that **both** signatures are accepted:

| n | honest success (one signature) | blind attack | informed attack |
|---|---|---|---|
| 4 | 70.3% | 14.1% | 30.1% |
| 8 | 80.6% | 4.7% | 9.5% |
| 16 | 72.2% | 0.28% | 0.56% |
| 32 | 52.4% | 0.0008% | 0.0016% |

These are attacks we found, not the best possible ones.

### How we checked it, three ways
1. **Formula**: the equation above.
2. **State vector**: for n = 2, 4 and 6 we kept every quantum amplitude, went through **every** possible A (3, 35 and 1,395 of them), and averaged. It matches the formula to about 15 decimal places.
3. **Monte Carlo**: we played the game 200,000 times per setting. A 95% confidence interval should contain the true value about 95% of the time. Ours did in 287 of 300 comparisons (95.7%).

**One odd result, and what we did.** At n=32, a blind guess worked 14 times when about 3 were expected. We checked all 14 hits separately and they were real. Repeating with fresh random numbers and ten times the trials gave 27 hits, with 30.5 expected. Stage 2 reran it with a different random generator and a different way of choosing A (see the start of Stage 2). The conclusion is that it was a rare fluke, not a bug.

### Three questions a judge might ask
**1. Why can't the attacker just copy the token first?**
Quantum mechanics has no operation that perfectly copies an unknown state (the no-cloning theorem). The attacker does not know A, so the state is unknown to them. Imperfect copying is still possible, which is why we test stronger attacks in Stage 3.

**2. If bits flip, how can the signature still be accepted?**
If the flip pattern happens to be a member of A, adding it to a member of A gives another member of A. The verifier cannot tell. For n=4 this is 1 flip pattern in 5 on average. For n=16 it is about 1 in 257.

**3. Is 80.6% good? Is n=8 the best key?**
No to both. 80.6% means about one honest signature in five fails, and at n=8 a simple attack already wins 9.5% of the time. n=8 only maximises honest success at p=0.02. It ignores security, and the peak may exist only because the all-zero string is rejected.


## Stage 2: is the peak at n=8 real?

### First, the odd n=32 result from Stage 1
At n=32 the blind guess worked 14 times in 200,000 tries, where 3.05 were expected.

| Check | Hits | Expected | What it means |
|---|---|---|---|
| Chance of 14 or more in that one setting | | | 0.0000041 |
| Chance that **some** of the 300 comparisons looks this extreme | | | at most 0.0012, about 1 in 800 |
| Fresh rerun, same code, 2 million tries | 27 | 30.5 | normal |
| **Different generator** (Philox for A, SFC64 for the guess) and a **different way to choose A**, 5 million tries | 65 | 76.3 | normal (p = 0.21) |
| The other five n=32 settings from Stage 1 | 16 | 15.3 | normal |

Could the guess have reused the random numbers that built A? In the Stage 1 code everything comes from one random stream, in order. A is drawn first and the guess is drawn later. A random stream never repeats a position (its period is 2^128), so they cannot share numbers. We also tested it: if the guess depended on A, the guess would be orthogonal to a different number of A's basis vectors than an unrelated guess is. Over 1 million tries the two patterns matched (chi-square p = 0.08). From Stage 2 on, the key, the honest device and the attacker each get their own random stream.

**Conclusion:** a rare fluke. A 1-in-800 event is uncommon but does happen, and every check shows the code is unbiased. All the numbers are in `results/stage2_recheck_n32.csv`.

### The new token: a coset
A **coset** is a subspace slid sideways by a fixed string: A + s = {a + s : a in A}. The coset token is

    |A_{s,s'}> = sum over a in A of (-1)^(a.s') |a + s>

- `s` slides the strings. Measuring gives a + s, and the verifier accepts anything in A + s.
- `s'` puts a minus sign on some strings. You cannot see the signs when you measure directly. After H on every qubit they turn into a slide: you get a string in A-perp + s'.
- s and s' are random and **secret**, just like A. The verifier stores them.
- **No string is rejected**, not even all-zero.

### Tiny worked example (n=4, same A as Stage 1)
A = {0000, 1100, 0110, 1010}, s = 0001, s' = 1000.
- Sign 0 is valid for A + s = {0001, 1101, 0111, 1011}.
- Sign 1 is valid for A-perp + s' = {1000, 0110, 1001, 0111}.
- The token is (|0001> - |1101> + |0111> - |1011>)/2. A minus sign appears where `a` shares an odd number of 1s with s' = 1000, which happens for a = 1100 and a = 1010.

**Does the orthogonality trick still work?** Suppose the attacker measured x = 0001. Of the four valid answers for message 1, two (1000 and 0110) are orthogonal to x and two (1001 and 0111) are not. The trick throws away half of all strings, but it also throws away half of the right answers, so it gains nothing.

**Why it fails in general.** For the plain subspace, every valid answer b is orthogonal to every a, so orthogonality is guaranteed. For the coset, (b + s').(a + s) = b.s + s'.a + s'.s, which depends on the secret shifts, so it is a coin flip. Put another way, measuring gives a + s with the same chance whatever s' is. The attacker's result therefore says nothing about s', and every guess is valid with chance exactly 2^k/2^n = 2^-k.

### Same n, same p: honest success and attack success
Here the attack means: sign one message honestly, then make the simple guess. Both signatures must be valid. From now on this "informed" orthogonal guess is the baseline attack for the subspace token. For the coset token every guess is equally good. Values at p = 0.02:

| n | honest: subspace | honest: coset | attack: subspace | attack: coset |
|---|---|---|---|---|
| 4 | 70.3% | 93.8% | 30.1% | 23.4% |
| 8 | 80.6% | 86.0% | 9.52% | 5.37% |
| 16 | 72.2% | 72.5% | 0.562% | 0.283% |
| 32 | 52.4% | 52.4% | 0.0016% | 0.0008% |

We also computed **exactly** the best possible guess after one honest, noiseless measurement, checking every possible key. For the subspace token at n = 4, 6 and 8, the orthogonal guess is already the best guess. For the coset token at n = 4 and 6, no guess beats 2^-k. This is exact only for "measure honestly, then guess". Cleverer attacks come in Stage 3.

### Separating the all-zero rule from the shift
We switch the two features on and off independently (n = 8, p = 0.02):

| | zero rejected | zero accepted |
|---|---|---|
| **no shift (subspace)** | honest 80.6%, attack 9.52% | honest 86.0%, attack **100%** (submit 0000 0000 twice) |
| **secret shift (coset)** | honest 85.6%, attack 5.35% | honest 86.0%, attack 5.37% |

What the table shows:
1. **The shift costs nothing in honest success.** A bit flip moves the result by the flip pattern e, and the result stays valid exactly when e is in A, whatever the shift. So without the zero rule both tokens give
   `survives(n,p) = q + (1-q)/(2^k+1)`, using the identity (2^k-1)/(2^n-1) = 1/(2^k+1).
2. **The zero rule is the whole honest-success difference.** On a subspace it costs a factor (1 - 2^-k), which is 6% at n = 8. On a coset it costs only (1 - 2^-n), because zero is rarely in A + s.
3. **The zero rule cannot simply be dropped from the subspace**, because all-zero is valid for both messages.
4. **The shift helps security.** It breaks the orthogonality trick, so the guess succeeds 1/16 = 6.25% of the time instead of 15/127 = 11.8% at n = 8. It also makes all-zero harmless.

### Does honest success still have a peak?
**No.** With the coset token, honest success is highest at the shortest key, n = 2, and falls with every extra pair of qubits, at every noise level from 0.001 to 0.2. It can be written as

    honest_coset = 1 - (1 - (1-p)^n) * 2^k/(2^k+1)

Both factors grow as n grows, so the result can only fall.

**The peak at n = 8 was an artefact of the all-zero rule.** You suspected this, and you were right.

This weakens the title. There is no best length for honest success on its own: shorter is always better for the honest user, and longer is always better against attackers. An "optimal length" can only come from a trade-off: the shortest n where the attack is small enough *and* honest success is high enough. That is Stage 5. A title such as *"How Long Must a Self-Destructing Quantum Key Be under Noise?"* would match that result.

### Recommendation
**Use the coset token as the main model from Stage 3 on.** Keep the subspace token as a comparison line.
- At every n it gives the honest user more and the simple attacker less.
- It needs no special case for all-zero.
- It is the form used in the coset paper (arXiv 2107.05692; see PAPERS.md).
- It costs one X gate per 1-bit of s, one Z gate per 1-bit of s', and 2n extra secret bits for the verifier. Stage 6 will check whether those extra gates matter under realistic noise.

### Three questions a judge might ask
**1. Why does a secret shift let you accept all-zero?**
All-zero is dangerous for the plain subspace because it lies in every subspace, so an attacker can submit it without knowing anything about A. In a coset, all-zero is valid only if the secret s happens to land in A, which has chance 2^-k. That makes it no more useful than any other guess.

**2. What if someone learns s and s'?**
Then the token is broken without even measuring it. Submit s for message 0 (0 + s is in A + s) and s' for message 1 (0 + s' is in A-perp + s'). So the shifts are part of the secret key, exactly like A, and must be stored as safely.

**3. If honest success always falls with length, what does "optimal length" mean?**
It means the shortest key that meets both targets, for example honest at least 90% and attack at most 1%. At p = 0.02, honest success is already 86.0% at n = 8 and 72.5% at n = 16, while the simple attack is 5.4% at n = 8 and 0.28% at n = 16. With this noise, no length gives both 90% and 1%. That is why Stage 4 (error-tolerant checking) and Stage 5 matter.


## Check before Stage 3: how much noise can a strict check tolerate?
**The claim:** with strict verification and the "measure honestly, then guess" attack, honest >= 90% and attack <= 1% can both hold only if the bit-flip rate is below about 0.75%.

**Why k >= 7:** the attack succeeds with honest x 2^-k, which is at most 2^-k. With k = 6 and honest at least 90%, the attack is at least 0.9/64 = 1.4%, which is too much. With k = 7 it is at most 1/128 = 0.78%. So n >= 14.

**Why the noise limit:** honest success falls as n grows, so the shortest key, n = 14, allows the most noise. Solving `1 - (1-q) * 128/129 = 0.9` for q = (1-p)^14 gives:
- **p <= 0.7559%** exactly, counting the lucky errors
- p <= 0.7498% without the lucky term

**So the claim is correct.** The lucky term barely matters, because it is a 1/(2^k+1) effect.

| Targets (honest, attack) | Attack model | Shortest n | Max bit-flip rate |
|---|---|---|---|
| 90%, 1% | measure, then guess | 14 | 0.7559% |
| 90%, 1% | **optimal (Stage 3)** | **16** | **0.6590%** |
| 95%, 1% | measure, then guess | 14 | 0.3686% |
| 95%, 1% | **optimal** | **16** | **0.3214%** |
| 90%, 0.1% | measure, then guess | 20 | 0.5260% |
| 90%, 0.1% | **optimal** | **22** | **0.4780%** |

It makes no difference here whether the guessing attacker is noisy or noiseless. All the rows are in `results/stage3_targets.csv`, including the subspace token for comparison.

## Stage 3: the best possible attack

### What counts as an attack
The attacker holds one token and may do **anything** quantum mechanics allows: add helper qubits, apply any gates, then measure. Finally they write down two strings, x and y. They win if x is in A+s **and** y is in A-perp+s'. Any such procedure is called a **measurement** (a POVM): one operator M_xy for each possible answer (x, y). The operators are positive and add up to the identity.

### What a semidefinite program (SDP) does
"Find the best measurement" is a search over matrices, and it is convex, so a computer can solve it exactly. The solver returns two things:
- **a measurement** that achieves some success. This is a *lower bound*: the attacker can do at least this well.
- **a certificate**, a matrix Y with Y >= Q_xy for every answer. This proves no measurement does better than Tr(Y), so it is an *upper bound*.

When the two meet, the answer is exact. For n = 4 the problem has 256 possible answers, each with a 16x16 matrix, and we solved it with no shortcuts.

### The shortcut that solves every n
Shifting the key by (u, v) shifts the winning answers by (u, v). So any good attack can be averaged over all shifts without losing anything. After averaging, the best attack is described by one quantum state, and its success is the largest eigenvalue of one matrix:

    rho_bar = average over A of |A><A|,  with entries  2^-k * P(x in A and y in A)

That probability takes only four values (x = y = 0; one of them 0; x = y; x != y). This makes the largest eigenvalue easy to find:

    best attack on the coset token = 2 / (2^k + 1)        (exact, for every n)

It is almost exactly **twice** the "measure, then guess" chance of 2^-k.

### Tiny worked example (n = 2, k = 1)
There are 3 possible lines A, and 16 shift pairs. Measuring and then guessing wins 1/2 of the time. The best attack wins **2/3**. The SDP, the eigenvalue and a gate-by-gate simulation all give 0.666666667.

### What the best attack looks like
1. Prepare n helper qubits in the state |0...0> + |+...+>, normalised.
2. Pair each token qubit with a helper qubit and do a **Bell measurement**: a CNOT, then H on the token qubit, then measure both.
3. Write the helper bits as x and the token bits as y.

**Why it works:** the token overlaps a little with |0...0> (overlap 2^(-k/2)) and a little with |+...+> (the same overlap). Sign 0 only uses the first and sign 1 only uses the second. The helper state checks for both at once, and each contributes about 2^-k, so the total is about 2 x 2^-k. Our simulation wins with exactly 2/(2^k+1) for **every** key at n = 2 and 4.

### Every attack we tried, coset token, noiseless attacker
| n | measure, then guess | best one-basis attack | pretty-good measurement | **optimal** |
|---|---|---|---|---|
| | exact | best found | exact for this attack | **exact** |
| 4 | 0.2500 | 0.3462 | 0.1857 | **0.4000** |
| 8 | 0.0625 | 0.0663 | 0.0169 | **0.1176** |
| 14 | 0.00781 | 0.00782 | 0.00030 | **0.01550** |
| 16 | 0.00391 | 0.00391 | 0.00008 | **0.00778** |

- The one-basis attack measures every qubit in a basis turned by pi/8 and submits the same string twice. It helps only for short keys.
- The "pretty-good measurement" is a standard choice, but here it is *worse* than plain guessing. Fancier is not automatically better.

**Comparison token (subspace, zero rejected):** the optimum is 8/9 at n = 2 and 0.5638 at n = 4. The simple attack gives 1/2 and 0.3214, and the coset optimum at n = 4 is 0.4. So the coset token is also safer against the best attack. We could only compute the subspace optimum up to n = 4.

### Does the minimum length change?
**Yes.** For honest >= 90% and attack <= 1%:
- the shortest key rises from n = 14 to **n = 16**
- the noise limit falls from 0.756% to **0.659%**

This is because 2/(2^7+1) = 1.55% is above 1%, while 2/(2^8+1) = 0.78% is below it. The other target pairs move the same way: one extra pair of qubits each.

### Has this number appeared before?
Yes, in a related game. In arXiv 2410.08160 (Schleppy, Soljanin and Swanson) the coset key is cut in half: Bob gets the first half, Charlie the second, and both are then told the secret subspace. Bob must give a string for sign 0 and Charlie one for sign 1, without talking. Their exact best chance is written as a long sum. We checked that this sum equals 2/(2^k+1), our single-holder answer, exactly for every k from 1 to 12 (`tests/test_literature.py`). Their paper never simplifies it to that form, and their game is different (split key, subspace announced). We have not proved that the two games always give the same number. So the poster says only that, to our knowledge, the single-holder value and its closed form have not been reported, and that they may be known to experts.

**Why might the two games agree? (Not proved.)** Here is the smallest case, k = 1 (2 qubits), done both ways.
- *Two players, subspace announced.* There are three 1-dimensional subspaces of 2-bit strings: {00, 01}, {00, 10} and {00, 11}. For the first, the key is a product state, Bob reads x from his qubit and Charlie reads z from his, and they always win. For the second, x sits on Charlie's qubit and z on Bob's, so the best they can do is 1/2. For the third, the key is a Bell pair and the paper shows 1/2 is again the best. Average: (1 + 1/2 + 1/2)/3 = 2/3.
- *One holder, subspace hidden.* Stage 3 found 2/(2^1+1) = 2/3.

The two games are hard in different ways. In the first, the players know the subspace but each holds only half the key and they cannot talk. In ours, one person holds the whole key but does not know the subspace. We do not have an argument that these two handicaps cost exactly the same.

**Conjecture.** For every k, the two-player game of arXiv 2410.08160 (2k qubits, subspace of dimension k) and our single-holder game (n = 2k) have the same optimal value, 2/(2^k+1). *Evidence:* exact agreement for k = 1 to 12 (`tests/test_literature.py`). *Status:* unproved.

### Three questions a judge might ask
**1. How do you know nobody can do better than 2/(2^k+1)?**
We have a certificate: a matrix Y with Y >= Q_xy for every possible answer, and Tr(Y) = 2/(2^k+1). Any measurement's success is at most Tr(Y). We also solved the full problem numerically for n = 2 and 4 *without* assuming the symmetry, and both bounds agree with the formula to about 14 decimal places.

**2. Does this cover an attacker with a perfect quantum computer?**
Yes. It assumes no noise and unlimited computing power and memory. It also covers noisy attackers, because a perfect attacker could add the noise themselves. It does **not** cover an attacker who holds several tokens with the same key, who can ask the verifier to test strings, or who uses side channels.

**3. Why can a clever attacker only double their chances, and not more?**
Each signature only needs the token to look a little like one of two fixed states, |0...0> or |+...+>, after removing the secret shift. The token's overlap with each is tiny (2^-k). The best one measurement can do is check both at once, so it collects two such tiny pieces. That is roughly double, not exponentially more.


## Stage 4: forgiving a few bit flips

### The idea
So far a signature had to be *exactly* right, and at p = 2% that is hopeless: Stage 3 needs n >= 16 to stop forgers, and at n = 16 only 72% of honest signatures survive. So we let the verifier forgive up to **t** wrong bits. Message 0 is accepted if the string is within **Hamming distance t** (at most t differing bits) of some string in A + s. The same goes for message 1 and A-perp + s'.

### Words you need
- **Hamming distance**: the number of positions where two strings differ. d(0110, 0011) = 2.
- **Ball of radius t**: all strings within distance t of a given string. Its size is V = 1 + n + C(n,2) + ... + C(n,t). For n = 26 and t = 1, V = 27.

### Tiny worked example (n = 4, t = 1, the same A and s as Stage 2)
Valid strings for message 0: A + s = {0001, 1101, 0111, 1011}. Allowing one wrong bit, the accepted strings are the union of four balls of size 5, which is **12 of the 16 strings**. A blind guess now passes 75% of the time. That is why short keys cannot afford to forgive errors.

### Honest success
The honest signature is accepted if the noise flipped at most t bits, plus a tiny lucky term (the flips happen to land close to another valid string). At p = 2%:
- n = 26, t = 1: between 90.52% and 90.55%, which is just above 90%
- n = 34, t = 2: about 97.0%

### Forgery
Each accepted region is now about V times bigger, so attacks get about V times better.
- **Measure, then guess:** succeeds with about V/2^k (exact for n <= 8, a Monte Carlo estimate over random keys beyond that).
- **The best attack we found** (exact for n <= 8, an estimate beyond): the Stage 3 measurement, but with helper qubits in a mix of all low-weight strings in *both* bases instead of just |0...0> + |+...+>. It gives about 2V/2^k. For every n <= 8 it is within 0.00006 of the exact optimum.
- **Upper bound (proved, every n):** no attack can beat about 2V/2^k. Precisely: 2^-k [(1+d) x (largest eigenvalue of a small Gram matrix) + V^2 (r - u)]. The proof covers each accepted region with V shifted copies of the strict one and reuses the Stage 3 matrix.
- For n <= 8 the exact optimum comes from the largest eigenvalue over every subspace, and the SDP at n = 4, t = 1 agrees: 0.971020.

### The answer at p = 2% (honest >= 90%, forgery <= 1%)
**Yes, error tolerance makes it possible. The smallest key is n = 26 with t = 1.**
- honest success at least **90.52%** (proved lower bound)
- forgery at most **0.639%** against *any* attack (proved upper bound); the best attack we found gets 0.633%

The lengths around it:

| n, t | honest | forgery: best attack found | forgery: proved upper bound | verdict |
|---|---|---|---|---|
| 22, 1 | 92.9% | 2.14% | 2.19% | fails (proved: even measure-then-guess beats 1%) |
| 24, 1 | 91.7% | **1.168%** | 1.184% | fails (an attack we found beats 1%) |
| **26, 1** | **90.5%** | **0.633%** | **0.639%** | **meets (proved)** |
| 28, 1 | 89.3% | 0.34% | 0.34% | fails (honest below 90%) |
| 32, 2 | 97.4% | 1.42% | 1.63% | fails (an attack we found beats 1%) |
| 34, 2 | 97.0% | 0.81% | 0.92% | meets (proved) |

With t = 0 nothing works, and n = 26 only just passes the honest target. Stage 5 will show how sensitive this is to p.

**Comparison token (subspace, zero rejected, accepted if near a *nonzero* element):** at n = 8, t = 1 its honest success is 95.6%, against 99.4% for the coset token. Its measure-then-guess forgery is 50.5% against 44.6%. The coset token stays ahead. We computed the subspace token's optimum only at n = 2.

### Three questions a judge might ask
**1. Why does forgiving one bit help the attacker so much?**
It makes every accepted region V times bigger (V = n + 1 for t = 1). A guess that had a 1-in-2^k chance now has about a V-in-2^k chance, and the best attack keeps its factor of 2 on top. So forgiving errors has to be paid for with more qubits: about log2(V) extra pairs.

**2. How do you know n = 24 fails, and not just that your bound is too loose?**
We found a real attack that forges 1.168% of the time at n = 24, t = 1, estimated over 150 random keys (95% interval 1.168% to 1.169%). The proved upper bound is 1.184%, so the true best value lies between 1.168% and 1.184%, which is above 1% either way. For n <= 8 we can compute the optimum exactly, and this attack family is within 0.00006 of it.

**3. Why not just accept "near A" for the subspace token?**
Because all-zero is in every A, so any string with at most t ones would pass, without even touching the token. That is why its rule is "near a **nonzero** element". The coset token has no such problem, because the secret shift moves every valid string away from all-zero.


## Stage 5: the shortest useful key, for every noise level

### The question
For each bit-flip rate p from 0.1% to 5%, what is the shortest key n, with tolerance t, for which we can **prove** both targets? We use only proved bounds:
- **honest success >= P(at most t of the n bits flip)**. This is an exact binomial probability, ignoring the small lucky term, so it is a guaranteed lower bound.
- **forgery <= the Stage 4 upper bound**, which holds for every possible attack. It does not depend on p.

For each n there is a largest tolerance the forgery target allows. A design (n, t) works at noise p if t is within that limit and the honest bound reaches the target.

### Tiny worked example (n = 26, t = 1, p = 2%)
- Honest: P(0 flips) + P(1 flip) = 0.98^26 + 26 x 0.02 x 0.98^25 = 0.5914 + 0.3138 = **0.9052**, which is at least 90%.
- Forgery: V = 27 strings within one flip. The bound is 0.639%, which is at most 1%. (This is the numerically computed Gram version; the hand formula of Step 6 gives a slightly looser 0.661%.)

### Results: the shortest proved design
| noise p from | honest >= 90%, forgery <= 1% | honest >= 95%, forgery <= 1% | honest >= 90%, forgery <= 0.1% |
|---|---|---|---|
| 0.10% | n=16, t=0 | n=16, t=0 | n=22, t=0 |
| 0.35% | | n=26, t=1 | |
| 0.50% | | | n=32, t=1 |
| 0.70% | n=26, t=1 | | |
| 1.40% | | n=34, t=2 | |
| 1.70% | | | n=42, t=2 |
| 2.10% | n=34, t=2 | | |
| 2.45% | | n=44, t=3 | |
| 2.70% | | | n=52, t=3 |
| 3.20% | | n=52, t=4 | |
| 3.30% | n=44, t=3 | | |
| 3.40% | | | n=60, t=4 |
| 3.90% | | n=62, t=5 | |
| 4.05% | n=52, t=4 | | |
| 4.15% | | | n=70, t=5 |
| 4.30% | | n=70, t=6 | |
| 4.60% | | | n=80, t=6 |
| 4.80% | n=62, t=5 | n=80, t=7 | |
| 4.95% | | | n=88, t=7 |

Read each column downwards: a design holds from its row until the next entry in the same column. **Every noise level from 0.1% to 5% has a proved design for all three target pairs.** Every row is in `results/stage5_shortest.csv`, with both margins, and `results/stage5_ranges.csv` gives the breakpoints.

### (26, 1) against (34, 2), for honest >= 90% and forgery <= 1%
| | (26, 1) | (34, 2) |
|---|---|---|
| honest bound at p = 2% | 90.52% (margin **0.52** points) | 96.98% (margin **6.98** points) |
| forgery bound | 0.639% (margin 0.36 points; target / bound = 1.57) | 0.916% (margin 0.08 points; target / bound = 1.09) |
| works up to p = | **2.064%** (only 0.064 points above 2%) | **3.286%** (1.29 points above 2%) |

- **(26, 1)** is the shortest key, but it sits on a knife edge. A device whose noise is 2.1% instead of 2.0% already fails.
- **(34, 2)** costs 8 more qubits, but tolerates 3.3% noise. Its forgery margin is thinner, but that margin does not change with p, and the true best attack is lower still (0.81% found in Stage 4).
- For a real 2% device, (34, 2) is the safer choice. For honest >= 95% it is the *shortest* design at 2% (it works up to 2.45%). Neither design reaches forgery <= 0.1%; that needs (42, 2).

### The highest noise that still works
| lengths tested up to | 90% / 1% | 95% / 1% | 90% / 0.1% |
|---|---|---|---|
| n = 32 | 2.06% (26, 1) | 1.38% (26, 1) | 1.67% (32, 1) |
| n = 64 | 5.16% (62, 5) | 4.30% (62, 5) | 4.11% (60, 4) |
| n = 128 | 7.07% (124, 12) | 6.31% (124, 12) | 6.40% (124, 11) |
| n = 256 | 8.33% (250, 26) | 7.73% (250, 26) | 7.97% (250, 25) |
| n = 512 | **9.19%** (502, 54) | 8.74% (512, 55) | 9.01% (512, 54) |

The limit keeps rising as keys get longer, but more and more slowly, towards about 11%.

### Where the 11% comes from: binary entropy h(t/n) = 1/2
**Check: yes.** The 11% estimate is exactly the point where the binary entropy h(t/n) equals 1/2. Solving h(τ) = 1/2 gives τ = 0.110028, and h(τ) = 0.5000000000000024 (from `results/stage5_ceiling.csv`; a test checks it).

**Binary entropy in one line.** h(x) = -x log2 x - (1-x) log2 (1-x). The number of n-bit strings with at most x·n ones is roughly 2^(n·h(x)). For example, h(0.11) ≈ 0.5, so about 2^(n/2) strings of length n have at most 11% ones.

**Why 1/2? Count two things.**
- The accepted region. For the sign-1 string, the verifier accepts anything within distance t of the right coset, and there are 2^k possible cosets (k = n/2). Around each coset it accepts a ball of V strings, with V ≈ 2^(n·h(t/n)).
- What an attacker can do. Without knowing s', a random guess lands in the accepted region with probability about V/2^k = 2^(n·(h(t/n) - 1/2)).
- If h(t/n) < 1/2, this probability shrinks to zero as n grows: good. If h(t/n) > 1/2, it climbs to almost 1: broken.
- Honest users need t/n a little above p, because for long keys the fraction of flipped bits is very close to p. So p must stay below the t/n at which h(t/n) = 1/2, which is 11.0%.

**Is the ceiling a weakness of our proof? Almost not at all.** We compared our proved bound with the plainest real attack: measure honestly, then guess. That attack has a proved *lower* bound, so beyond its limit no proof technique could rescue the design.

| n | largest t before the real attack passes 1% | largest t our bound proves safe | max p, proved (honest ≥ 90%) | max p, best any proof could give |
|---|---|---|---|---|
| 64 | 5 | 5 | 5.00% | 5.00% |
| 128 | 12 | 12 | 6.85% | 6.85% |
| 256 | 27 | 26 | 8.13% | 8.48% |
| 512 | 55 | 55 | 9.19% | 9.19% |
| 1024 | 111 | (not computed) | | 9.70% |
| 2048 | 224 | (not computed) | | 10.10% |
| ∞ | | | | 11.0% (estimate) |

The two agree except at n = 256, where they differ by one step of t. So for this verification rule, the ceiling comes from a real attack, not from looseness in our bound.

**What the 11% is a limit of, and what it is not.**
- It *is* a limit of our setup: a uniformly random coset token, the verification rule "accept if within distance t of the coset", and our proved bound (which, as the table shows, is nearly tight for that rule).
- It is *not* a limit of the token idea, or of noise-tolerant quantum tokens in general. Nothing here rules out other designs. Examples: choosing A from a good error-correcting code instead of at random, decoding with that code's structure, or error correction on the device. For comparison, the BB84-based tokens of Behera, Sattath and Shinar (arXiv 2105.05016, see PAPERS.md) tolerate up to 14% noise in their setting. We have not studied such designs and make no claim about them.
- Even within our design it is a *long-key trend*, not a proved threshold for any finite n. The proved values are the rows of the table.

### Three questions a judge might ask
**1. Your title says "optimal length". Which one is it?**
For each noise level, it is the shortest key we can *prove* meets both targets (the table above). Shorter keys are always better for the honest user, and longer keys are always better against forgers. So the optimum is where the two targets just meet, and it moves with p.

**2. Why recommend 34 qubits when 26 already works at 2%?**
Because 26 works only up to 2.06%, so a small calibration error would break it. 34 works up to 3.29%. The margin is worth eight qubits.

**3. Why does the tolerable noise keep rising with longer keys?**
With many qubits, the fraction of flipped bits concentrates very close to p (the law of large numbers). So a tolerance just above p x n catches almost all honest errors. The cost is that the forgiven region has about 2^(n H(t/n)) strings, and that must stay well below 2^(n/2), which caps t/n near 11%.

## Stage 6: the token on simulated IBM hardware
Everything here is a **simulation**. The "devices" are calibration snapshots of three IBM chips that ship inside the `qiskit-ibm-runtime` package. Nothing contacts IBM, and no account or API key is used.

### The idea
Until now, noise was one simple rule: every measured bit flips on its own with probability p. A real token has to be *built* by a circuit of gates, and then *stored* until someone signs. Each gate can fail, a failure on one qubit can spread to others through CNOT gates, stored qubits slowly decay, and readout sometimes misreads a bit. Stage 6 builds the token as a real circuit and puts that circuit through the measured error rates of real chips. Then it asks: are the errors still like independent bit flips, and do the Stage 5 designs (26, 1) and (34, 2) still work?

### Words you need
- **Circuit**: the list of gates that builds the token. **CNOT**: a two-qubit gate that flips a target qubit if the control qubit is 1.
- **Connectivity / routing**: on IBM chips, a qubit can only interact with two or three neighbours. To join two distant qubits, the compiler inserts **SWAP** gates, each costing three two-qubit gates.
- **Calibration**: the measured error rates of one chip on one day. These include every gate's error, the readout error, and **T1** and **T2**. T1 is how long a 1 takes to decay to 0; T2 is how long a superposition keeps its phase.
- **Pauli error**: a random X (bit flip), Z (phase flip) or Y (both) on a qubit. A **stabilizer simulator** can follow huge circuits like ours exactly, but only if all errors are Pauli errors.
- **Pauli twirl**: the standard way to turn a non-Pauli error, such as decay, into the closest Pauli error (the one with the same "Pauli-transfer diagonal"). **We use it, and we measured how much it changes the answers.**
- **Effective p**: the independent bit-flip rate that would give the same honest success as the real circuit. It translates a device back into Stage 5's language.

### Tiny worked example: building and breaking the n = 4 token
Use A = {0000, 1100, 0110, 1010}, written as qubits 1 to 4 from the left, as in Stage 1.
- Its two basis rows are 1010 and 0110. Their first 1s ("pivots") are qubits 1 and 2.
- The circuit: H on qubits 1 and 2 makes all four values c1 c2 equally likely. Then CNOT 1→3 and CNOT 2→3 set qubit 3 = c1 + c2. The result is (|0000> + |1010> + |0110> + |1100>)/2 = |A>. Two CNOTs in all.
- For the coset token, X on qubit 4 (s = 0001) and Z on qubit 1 (s' = 1000) follow.

Now let one error happen:
- **A harmless spread.** An X error on qubit 1 just before CNOT 1→3 is copied to qubit 3. The error becomes 1010, which is a member of A, so the token is unchanged. One fault caused a two-bit flip, and it does no damage.
- **A harmful spread.** A Z error on qubit 3 *between* the two CNOTs is copied backwards to qubit 2 (Z errors travel from target to control). For sign 1 (H, then measure) it shows up as the bit pattern 0110. That pattern is not in A-perp = {0000, 1110, 0001, 1111}, but it is at distance 1 from 1110. So a single fault gives two flipped bits, which t = 1 still forgives.

This is the heart of Stage 6: one gate fault can flip several bits at once, so the flips are **correlated**, and sometimes the coset structure swallows them.

### How we simulated it
1. **Circuit**: Hadamards on the pivots, then CNOT fan-out in parallel layers, then X^s Z^{s'}. Qiskit compiles it to each chip's native gates. At n = 26 that is about 84 two-qubit gates, and at n = 34 about 144, if every pair of qubits can interact ("all-to-all", a what-if). With the chip's real wiring ("device") it is 508 and 1065 two-qubit gates on FakeTorino, because of routing (`results/stage6_circuits.csv`).
2. **Noise**: gate errors are exactly Qiskit Aer's published model for each chip. A test checks they equal `NoiseModel.from_backend` to 1e-12. Idle qubits decay with their own T1 and T2, and readout uses the calibrated rates P(1|0) and P(0|1).
3. **Two simulators, cross-checked.** Aer's stabilizer method runs the circuit for n up to 34. Our own Pauli-frame sampler follows each error through the gates and so gives the *exact error pattern* of every shot, which Aer cannot. They agree: 60 comparisons, mean z = -0.04, largest |z| = 2.8 (`stage6_aer_check.csv`). A test also plants a certain error at random places and checks that both give the identical result, on a CZ chip and on an ECR chip.
4. **The twirl, checked.** For n = 4, 6 and 8 we computed the *exact* answer with full density matrices, including real (non-Pauli) decay (`stage6_twirl_check.csv`):
   - With no storage, the twirl changes honest success by at most 0.0004.
   - During storage, a plain twirl can be badly wrong for sign 0: by up to 0.30 after 100 µs. The reason is that real decay only turns 1s into 0s, while the twirl flips both ways.
   - So storage is handled exactly instead. For sign 0, decay before a computational-basis measurement is exactly "each 1 becomes 0 with probability 1 - e^(-τ/T1)". For sign 1 (H, then measure), the twirl of the storage step gives exactly the same statistics as real decay: both shrink the X-basis signal by e^(-τ/T2).
   - With this, our sampler agrees with the exact density matrices to within 0.005 everywhere, which is the size of the sampling error.

The three chips (`stage6_calibration.csv`):

| chip (snapshot date) | 2-qubit gate error | readout error P(1\|0) / P(0\|1) | T1 / T2 |
|---|---|---|---|
| FakeTorino (2025-02-26) | 0.41% | 2.0% / 2.3% | 185 / 141 µs |
| FakeKingston (2026-04-15) | 0.18% | 0.9% / 1.1% | 283 / 144 µs |
| FakeSherbrooke (2025-02-26) | 0.75% | 2.1% / 1.4% | 278 / 170 µs |

### How far is real noise from independent bit flips?
Columns: mean flip rate; how much more the number of flipped bits varies than for independent flips (1.0 = independent); the average and largest correlation between two bits; honest success for the real circuit and for independent flips with the *same* per-bit rates. Stored time 0, worse of the two signs (`stage6_noise.csv`).

| chip, wiring, design | flip rate | variance ratio | pair correlation (mean / max) | honest, real | honest, independent | effective p |
|---|---|---|---|---|---|---|
| Kingston, all-to-all, (26, 1) | 2.7% | 3.1 | 0.07 / 0.40 | 89.6% | 84.5% | 2.11% |
| Kingston, all-to-all, (34, 2) | 3.5% | 4.1 | 0.07 / 0.42 | 91.2% | 88.9% | 3.11% |
| Torino, all-to-all, (26, 1) | 6.1% | 3.3 | 0.07 / 0.41 | 71.3% | 52.0% | 4.08% |
| Torino, all-to-all, (34, 2) | 8.1% | 4.2 | 0.08 / 0.46 | 71.9% | 47.1% | 5.44% |
| Torino, device, (26, 1) | 26% | 2.0 | 0.04 / 0.40 | 6.1% | 0.8% | 16.2% |
| Torino, device, (34, 2) | 36% | 1.3 | 0.01 / 0.20 | 0.8% | 0.5% | 23.2% |

What this says:
1. **The flips are clearly correlated.** With all-to-all wiring at n = 26 and 34, the count of flipped bits varies 3.1 to 4.2 times more than for independent flips, and some pairs of bits have correlation above 0.4. (On the wired chips at n = 34 almost every bit is wrong anyway, so the noise looks random again: ratio 1.0 to 1.4.) The source is the CNOT spreading shown above. At n = 8 the effect is small (variance ratio 1.2 to 1.5).
2. **Correlation alone helps the honest user.** At the same per-bit rate, real circuits fail less often than independent flips: 0.53 to 1.00 times as often at the design tolerances, (26, 1) and (34, 2) (close to 1 only where nearly every shot fails anyway). This reverses when failures are rare: with a larger tolerance (t = 2 or 3 at n = 16 to 34) correlated noise can fail up to 23 times as often as independent noise, because the rare failures are bursts of several flips at once (for example 0.010% against 0.0004% on Kingston, all-to-all, n = 16, t = 3). The errors bunch up, so more shots have no error at all, and some bunches land inside the coset and are harmless. One exception: at n = 8, t = 1 on the wired chips, real noise fails between 0.86 and 1.46 times as often as independent noise.
3. **The real problem is the size of the rate, and that it grows with n.** The per-bit rate is far above the readout error alone. Two-qubit gates are the biggest source (`stage6_sources.csv`): on Torino, all-to-all, n = 34, gate errors alone give 6.1% per bit and readout alone 2.2%. And the circuit needs about k²/2 CNOTs, so every qubit sees more gates as n grows. Stage 5 treated p as fixed; on hardware, p grows with the key length.
4. **The effective p translates a chip into Stage 5's terms.** By definition, a design reaches 90% exactly when its effective p is below its Stage 5 limit (2.06% for (26, 1) and 3.29% for (34, 2)), so this is a translation, not a separate test. What it adds is the distance from the line. Kingston all-to-all gives 2.11% for (26, 1), just above its limit, and 3.11% for (34, 2), just below its limit. Torino all-to-all gives 4.1% and 5.4%, about twice the limits. One real check is hidden in the last two columns of `stage6_noise.csv`: the effective p computed with the exact independent model (lucky errors included) agrees with the binomial-bound version to within 0.0004 for the all-to-all designs, so ignoring lucky errors costs almost nothing there. (It differs more on the wired chips, where honest success is close to 0 and the effective p is poorly determined.)

### Do (26, 1) and (34, 2) still meet the targets? (stored time 0)
Honest success for the worse sign, with a 95% interval over 12 random keys (`stage6_designs.csv`). Forgery is still ≤ 1% by the Stage 4 proof (see the attack section below for what noise does there).

| chip and wiring | (26, 1): honest | 90%? | (34, 2): honest | 90%? | 95%? |
|---|---|---|---|---|---|
| Kingston, all-to-all | 89.6% [89.1, 90.1] | unclear | 91.2% [90.5, 91.9] | **meets** | fails |
| Torino, all-to-all | 71.3% | fails | 71.9% | fails | fails |
| Sherbrooke, all-to-all | 54.9% | fails | 49.0% | fails | fails |
| Kingston, device | 15.4% | fails | 3.7% | fails | fails |
| Torino, device | 6.1% | fails | 0.8% | fails | fails |
| Sherbrooke, device | 0.6% | fails | 0.5% | fails | fails |

**Was the qubit choice fair?** For the BB84 token we hand-picked the qubits with the lowest readout error. To give the coset token the same advantage, every coset circuit on real wiring also gets a noise-aware choice (`qtoken/layout.py`). We grow connected patches of the chip from the best qubits (lowest readout error plus two-qubit gate error), route the circuit inside each patch, and keep whichever version, the compiler's own included, has the best chance of no error at all. The compiler's own choice won 57% of the time (165 of 288 circuits, `stage6_layout.csv`), probably because Qiskit already moves the routed circuit onto better qubits afterwards (VF2PostLayout). Squeezing into a small good patch costs extra SWAPs. The results barely moved, and no verdict changed: Torino (26, 1) went from 5.8% to 6.1%, and every other design result changed by less than 0.03 percentage points (`stage6_designs.csv`).

**Plainly:**
- On the chips' real wiring, neither design works. Routing multiplies the gate count by about 6 to 9, and honest success collapses.
- Only in the all-to-all what-if with the newest chip's error rates does (34, 2) reach 90%. (26, 1) sits right on the line there, and nothing reaches 95%.

How much better would the hardware have to be? Multiply every gate, idle and readout error by a factor (`stage6_hardware_needed.csv`):

| for honest ≥ 90% | (26, 1) | (34, 2) |
|---|---|---|
| Kingston, all-to-all | × 0.96 | already met |
| Torino, all-to-all | × 0.42 | × 0.41 |
| Sherbrooke, all-to-all | × 0.26 | × 0.23 |
| Kingston / Torino / Sherbrooke, device | × 0.085 / 0.058 / 0.028 | × 0.060 / 0.033 / 0.015 |

So with real wiring, errors would need to be roughly 12 to 70 times smaller.

### How long can a token be stored?
After the token is built, it waits. Every qubit decays, and for sign 1 the dephasing time T2 is what matters. Honest success for the worse sign (`stage6_storage_limit.csv`):

| longest storage with honest ≥ 90% | (26, 1) | (34, 2) |
|---|---|---|
| Kingston, all-to-all, today's errors | fails before storage | **1.4 µs** |
| Kingston, all-to-all, errors × 0.25 | 4.4 µs | 7.5 µs |
| perfect gates and readout (storage decay only), Torino / Kingston / Sherbrooke, all-to-all | 5.9 / 6.0 / 6.9 µs | 9.4 / 9.8 / 11.1 µs |
| every other case at today's errors | fails before storage | fails before storage |

**Why only microseconds?** A quick check by hand:
- For sign 1, each qubit flips with probability about τ/(2·T2) after storing for τ.
- The Stage 5 limit for (34, 2) is p = 3.29%. So τ ≈ 2 × 0.0329 × 141 µs ≈ 9.3 µs, close to the simulated 9.4 µs.
- (34, 2) lasts longer than (26, 1) because it forgives two flips.

Without error correction or a much better memory, these tokens really do "self-destruct" within microseconds.

### The best attack on a noisy token (small n only)
We ran the exact optimal attack from Stage 3 as a circuit: helper qubits in |0..0> + |+..+>, then a Bell measurement on each token-helper pair. It was simulated with exact density matrices on Torino's typical error rates, averaged over every subspace (`stage6_attack.csv`):

| n, t = 0 | noiseless | noisy token, perfect attacker | same, token stored 20 µs | attacker also on the noisy chip |
|---|---|---|---|---|
| 2 | 0.667 (= 2/3, Stage 3 exact) | 0.666 | 0.596 | 0.631 |
| 4 | 0.400 (= 2/5, Stage 3 exact) | 0.397 | 0.311 | 0.333 |

- The noiseless circuit hits the Stage 3 optimum 2/(2^k+1) exactly, which is a test.
- Noise only *lowered* the attack. This supports, but does not prove, the assumption that device noise cannot help an attacker (ASSUMPTIONS.md item 40).
- With t = 1, n = 2 and 4 are too small to mean anything: the forgiven region covers almost everything.

### Three questions a judge might ask
**1. So the scheme does not work on today's computers?**
Not with this circuit on this wiring, and not for longer than a few microseconds anywhere. The two obstacles are routing, which adds about 6 to 9 times more gates on a chip where each qubit has only a few neighbours, and storage decay. The newest chip's error rates with all-to-all wiring do give (34, 2) over 90% for about 1.4 µs. Long-lived tokens would need error correction or a far better quantum memory. This matches the original paper's own remark that the scheme "does not tolerate constant level of noise out of the box" (PAPERS.md).

**2. Why should we trust a simulator?**
- Two independent simulators (Aer, and our Pauli-frame sampler) agree on the same circuits, and exact density matrices agree with both at small n.
- The gate-noise model equals Qiskit's published one exactly.
- The limits: a fake backend is one past calibration, not today's chip. Real chips also have effects we left out, such as crosstalk, leakage and drifting calibrations. And a cleverer, hardware-aware circuit could need fewer gates.

**3. Was your independent bit-flip model wrong?**
Partly.
- The flips are correlated: their count varies up to 4 times more than the model assumes. But that alone makes honest success a little *better*, not worse.
- What the model missed is that the flip rate depends on the circuit, so it grows with n.
- So describe a chip by its effective p, the independent rate that gives the same honest success, and read the Stage 5 tables with that. For example, Kingston with all-to-all wiring is like p = 3.1% at n = 34, below the 3.29% that (34, 2) can take.

## BB84 comparison: a token made of separate qubits
### The idea
A BB84 token is the simplest kind of quantum token: no entanglement at all. This is our own simplified version, in the style of the BB84 tokens of arXiv 2105.05016 (see PAPERS.md).
- For each of n qubits the key holds a bit x_i and a basis θ_i. Qubit i is |x_i> if θ_i = 0, or H|x_i> (|+> or |->) if θ_i = 1.
- **Sign b**: measure every qubit in basis b (H first if b = 1).
- **Verify**: look only at the positions where θ_i = b. There the honest result equals x_i. Accept if at most t of them are wrong.
- A forger must get the Z-basis answer right on the θ = 0 positions *and* the X-basis answer right on the θ = 1 positions, without knowing which positions are which.

### Tiny worked example (n = 1)
- The key is (x, θ), say (1, 1), so the qubit is |->. Honestly signing message 1: apply H, get 1, the verifier checks it and accepts.
- A forger wants two answers, a for message 0 and c for message 1. It wins if a = x when θ = 0, or c = x when θ = 1.
- If it measures in Z and sends the same result for both, it wins whenever θ = 0, and half the time when θ = 1: 3/4 in all.
- If it measures halfway between the two bases, at angle π/8 (the "Breidbart" basis), it wins with cos²(π/8) ≈ 0.854. This is the best possible.
- With n qubits and no tolerance, the best is cos²(π/8)^n (`results/bb84_strict.csv`).

### Forgery with tolerance: what is exact, what is proved
1. **Exact, any n**: the best forgery equals 2^n × (largest eigenvalue of one operator Q_00). It is reached by a "Pauli-covariant" measurement. This is the same symmetry trick as the coset optimum in Stage 3, and a test builds that measurement and scores it directly against the rule.
2. **Computed exactly for n ≤ 10** by building Q_00 (`bb84_exact_small.csv`).
3. **Proved bound, any n**: the rule "at most t wrong for each message" implies "at most 2t wrong in total". For the total rule, every operator involved is diagonal in one basis, so the eigenvalue has a closed form: P(Binomial(n, sin²(π/8)) ≤ 2t). This is exact for the total rule and an upper bound for ours.
4. **Best found**: the Breidbart attack, exact formula.

At n = 10, t = 1, for example: best found 0.693 ≤ exact 0.720 ≤ bound 0.829. So the proved bound is somewhat loose: 1 to 3 times the best attack over all the designs, and 2 times at (76, 2) (bound 0.93%, Breidbart 0.46%).

**Honest success** with independent flips at rate p is exactly P(Binomial(n, p/2) ≤ t). A qubit counts as an error only if it is checked (probability 1/2) and flipped (probability p).

### Results: coset against BB84, proved bounds only (`bb84_shortest.csv`, `stage5_shortest.csv`)
| | coset | BB84 |
|---|---|---|
| no tolerance, forgery ≤ 1% | n = 16 | n = 30 |
| no tolerance, forgery ≤ 0.1% | n = 22 | n = 44 |
| p = 2%: honest ≥ 90%, forgery ≤ 1% | (26, 1) | (76, 2) |
| p = 2%: honest ≥ 95%, forgery ≤ 1% | (34, 2) | (76, 2) |
| p = 2%: honest ≥ 90%, forgery ≤ 0.1% | (42, 2) | (96, 2) |
| highest p for keys up to 512 qubits (90%/1%) | 9.19% | 8.83% |
| long-key limit of the verification rule (estimate) | 11.0% (h(t/n) = 1/2) | 14.6% (sin²(π/8)) |

- **On paper the coset key is shorter at every noise level we tested** (0.1% to 5%), for all three target pairs: by a factor of 1.15 to 2.9 for honest ≥ 90% and forgery ≤ 1% (the smallest gap is at p = 0.7%, 26 against 30 qubits, just after the coset key has had to step up from 16), 1.9 to 2.9 for 95%/1%, and 2.0 to 3.0 for 90%/0.1%. Each extra coset qubit cuts the forger's chance by about 1/√2 ≈ 0.71; each BB84 qubit only by about 0.85.
- **For very long keys BB84 tolerates more noise**: its rule's limit is 14.6% against 11.0%. Why 14.6%? Honest errors per checked position are about p, so honest needs t/n > p/2. The bound stays small only while 2t/n < sin²(π/8). Together, p < sin²(π/8) ≈ 14.6%. (The paper reports "up to 14%" for its own scheme; we have not checked that their rule matches ours.) Both limits are limits of the verification rules and of our bounds, not of quantum tokens in general.

### On the simulated IBM chips (`stage6_bb84_designs.csv`)
The design (76, 2) was run with the same noise model and simulators as Stage 6.
- The BB84 circuit has no two-qubit gates (just X and H on each qubit), so no routing is needed.
- On the real chips we used the 76 qubits with the lowest readout error. With no two-qubit gates the compiler has no reason to choose good qubits itself, and would take qubits 0 to 75.

| chip | honest, real wiring (best 76 qubits), worse sign | honest, all-to-all (typical qubit) |
|---|---|---|
| Kingston | 99.7% | 99.2% |
| Torino | 97.9% | 94.6% |
| Sherbrooke | 98.3% | 97.0% |

- **BB84 meets 90% on every chip, where the coset designs failed on every real-wiring case.** The flips are independent (variance ratio 1.00), exactly as the Stage 1 model assumed, because nothing spreads errors between qubits.
- Storage is still short. With today's errors, (76, 2) stays above 90% for only 2.6 to 3.6 µs on the real chips (`stage6_bb84_storage_limit.csv`).
- The trade-off for the poster: **the coset key is shorter on paper, the BB84 key works on today's hardware.**

### Three questions a judge might ask
**1. Is your BB84 scheme the one in the paper?**
No. It is our simplified version, built to compare like with like: same honest and forgery targets, same noise model, same kind of attacker. We describe the paper only from the parts we read (PAPERS.md). Its verification rule and its proofs may differ from ours.

**2. Is the coset token's advantage real, or an artefact of your bounds?**
Both sides use proved bounds.
- BB84's bound is at most 3 times above an attack we can actually run (`bb84_shortest.csv`), while BB84 needs 1.15 to 3 times more qubits (about 3 times at p = 2%). Even BB84's strict optimum, which is exact, needs 30 qubits against the coset's 16.
- At n = 76 the bound and the best attack differ by a factor of about 2. A factor of 3 in forgery is worth only about 7 extra BB84 qubits (each multiplies the forger's chance by about 0.85).
- So a perfect BB84 proof could not close the gap.

**3. Then why would anyone use BB84?**
- It needs no entanglement. On our simulated chips it works where the coset key fails, because the coset circuit needs about k²/2 CNOTs plus routing.
- For very long keys, its verification rule also tolerates more noise (14.6% against 11.0%).

## Stage 7: the poster figures

### The idea
Four pictures tell the whole story: how the key works (a), how hard it is to cheat (b), how short a key can be under noise (c), and whether today's chips could run it (d). Each is drawn by its own script in `figures/`, which reads only the CSV files in `results/`, so every number on the poster comes from the code. `python figures/make_all.py` redraws all four as PNG and SVG.

### How to read each figure
- **(a) How it works.** The n = 4 key from Stage 2. Its script computes the 16 amplitudes exactly and saves them to `results/fig_a_coset_example.csv` first. The bottom row is the key point: after measuring once (sign 0), the key is just the string 0001. Applying H then gives all 16 strings with chance 1/16 each, and only 4 of them are accepted for sign 1, so 25%.
- **(b) Best possible cheat.** A log scale: each step down the axis is 100 times smaller. The circled points mark the first length where each line drops below 1%: n = 14 (measure, then guess), n = 16 (coset, best possible) and n = 30 (BB84, best possible). No noise here.
- **(c) Shortest proved length.** Each step up a staircase means one more forgiven error t. Filled points come from the full search (p up to 5%), hollow ones from the "highest p with keys up to 64, 128, 256, 512 qubits" table. The vertical lines are each verification rule's long-key limit: 11.0% for ours, 14.6% for BB84's.
- **(d) Reality check.** One row per chip and design, showing the worse of the two signs. Filled squares are the real wiring and hollow circles all-to-all, with 95% intervals (mostly smaller than the marker).

### Tiny worked example: reading one point
In (c), find p = 2% on the horizontal axis and go up to the blue staircase: it sits at n = 26, labelled (26, 1). That means a 26-qubit coset key that forgives 1 wrong bit is the shortest one we can prove meets both targets at 2% noise (`stage5_shortest.csv`: honest at least 90.5%, forgery at most 0.64%). The orange staircase at the same p is at 76: BB84 needs (76, 2).

### Design choices
- Drawn at print size (26 cm wide, one column of an A0 poster) with no text under 24 pt, readable from about 1.5 m.
- Okabe-Ito colours, which stay distinct for the common kinds of colour blindness. Colour is never the only cue: coset is always blue circles with solid lines, BB84 vermilion squares with dashed lines, measure-then-guess grey triangles with dotted lines, and every line is labelled on the plot.

### Three questions a judge might ask
1. **"Figure (b) says 16 qubits, but your design is 26. Why?"** Figure (b) has no noise and forgives no errors. Forgiving one error (needed at 2% noise) gives the cheater more ways to win, so the key must be longer to keep forgery under 1%.
2. **"Figure (c) says the coset key is better, figure (d) says BB84 is better. Which is it?"** Both. On paper, with independent bit flips, the coset key is 1.15 to 3 times shorter. On today's chips, preparing the entangled coset key takes hundreds of two-qubit gates, and those errors swamp it. BB84 needs none. Which wins depends on the hardware.
3. **"Are the 11% and 14.6% lines thresholds of the schemes?"** No. Each is where *our* verification rule and *our* bound stop working for very long keys. A different rule, or a tighter proof, could move them. The 11% is an estimate (where h(t/n) = 1/2), not a proved threshold.

## Appendix: proof of the Stage 4 forgery upper bound

Written for a reader who knows quantum information. Code: `qtoken/tolerant.py` (`forgery_upper`, `gram_top`). Each step was also checked numerically at n = 4, 6, 8 (see the end).

### Setting and notation
- n = 2k. A is a uniformly random k-dimensional subspace of F_2^n. s, s' are uniform in F_2^n, and all three are independent.
- |A> = 2^(-k/2) sum over a in A of |a>. The token is |A_{s,s'}> = X^s Z^s' |A> (equal to sum over a of (-1)^(a.s') |a+s>, up to a global sign). Here X^u means X on each qubit where u has a 1, and similarly Z^v. Write W_uv = X^u Z^v.
- B_t = strings of weight at most t, and V = |B_t| = sum over i <= t of C(n,i).
- The verifier accepts the pair (x, y) iff x is in R_0 = A + s + B_t **and** y is in R_1 = A-perp + s' + B_t.
- The attacker receives one copy of the token. Any attack (helper qubits, unitaries, measurement, classical post-processing) is described by a POVM {M_xy} on the token's 2^n-dimensional space, with M_xy >= 0 and sum M_xy = I.
- rho_key = |A_{s,s'}><A_{s,s'}|, and Q_xy = E_key[ 1(x in R_0) 1(y in R_1) rho_key ].
- Success: P = sum over x, y of Tr(M_xy Q_xy).

### Claim
For every attack,

    P <= 2^-k [ (1+d) * lambda_max(Gamma) + V^2 (r - u) ]
      <= 2V * 2^k (1 + V 2^-k) / (2^k+1)^2  +  2^-k V^2 (r - u)

where d = (2^k-1)/(2^k+1), r = (2^k-1)/(2^n-1), u = (2^k-1)(2^k-2)/((2^n-1)(2^n-2)), and Gamma is the V^2 x V^2 Gram matrix defined in Step 5. For t = 0 the right-hand side is 2/(2^k+1) + 2^-k (r - u), just above the exact Stage 3 value 2/(2^k+1).

### Step 1: all Q_xy are unitarily equivalent
W_xy |A_{s,s'}> = (sign) |A_{s+x, s'+y}>, so W_xy rho_{A,s,s'} W_xy^dagger = rho_{A,s+x,s'+y}. Also x is in A+s+B_t iff 0 is in A+(s+x)+B_t, and likewise for y. Substitute s -> s + x and s' -> s' + y; this is a bijection, and the uniform distribution of (s, s') is unchanged. This gives

    Q_xy = W_xy Q_00 W_xy^dagger   for every x, y.

### Step 2: reduce to one largest eigenvalue
For positive semidefinite M and Q, Tr(MQ) <= Tr(M) lambda_max(Q). By Step 1, lambda_max(Q_xy) = lambda_max(Q_00) for every (x, y). So

    P <= lambda_max(Q_00) * sum Tr(M_xy) = lambda_max(Q_00) * Tr(I) = 2^n lambda_max(Q_00).

(This is the SDP dual certificate Y = lambda_max(Q_00) I. Without tolerance it is tight, which is the Stage 3 result.)

### Step 3: cover the accepted region by V x V shifted strict regions
0 is in A + s + B_t iff s is in A + B_t, and similarly s' is in A-perp + B_t. Hence

    Q_00 = 4^-n E_A [ sum over s in A+B_t, s' in A-perp+B_t of W_ss' |A><A| W_ss'^dagger ].

The map (a, e1, b, e2) -> (a + e1, b + e2), with a in A, b in A-perp and e1, e2 in B_t, is **onto** (A + B_t) x (A-perp + B_t). Every term is positive semidefinite, so the sum over (s, s') is at most the sum over all (a, e1, b, e2). In that sum, X^a |A> = |A> (adding a in A just permutes A) and Z^b |A> = |A> (b.a = 0 for every a in A), so W_(a+e1)(b+e2) |A> = (sign) W_e1e2 |A>. Each (e1, e2) then appears |A| x |A-perp| = 2^n times:

    Q_00 <= 4^-n * 2^n * sum over e1, e2 in B_t of W_e1e2 rho_bar W_e1e2^dagger,   rho_bar = E_A |A><A|.

Combining with Step 2: **P <= lambda_max(S)**, where S = sum over e1, e2 in B_t of W_e1e2 rho_bar W_e1e2^dagger.

### Step 4: the exact spectrum of rho_bar
<x|rho_bar|y> = 2^-k G_xy, where G_xy = P(x in A and y in A). For a uniformly random k-dim subspace this takes four values:
- G_00 = 1
- G_0x = G_xx = r for x != 0
- G_xy = u for distinct nonzero x, y

Let |w> = (2^n - 1)^(-1/2) times the sum over nonzero x of |x>. Then:
- On vectors orthogonal to both |0> and |w>, G acts as (r - u) I, since the all-ones part and the first row both vanish.
- On span{|0>, |w>}, G is the matrix [[1, sqrt(N) r], [sqrt(N) r, r + (N-1) u]] with N = 2^n - 1. One checks that sqrt(N) r = sqrt(d) and r + (N-1) u = d. So the matrix is [[1, sqrt d], [sqrt d, d]], which has rank one and eigenvalue 1 + d.
- Its eigenvector psi is proportional to |0> + sqrt(d) |w>, which is proportional to |0...0> + |+...+>. Since <0...0|+...+> = 2^-k, normalising gives psi = alpha (|0...0> + |+...+>) with alpha^2 = 1/(2 + 2^(1-k)).

Since 0 <= u <= r:

    G = (1+d) |psi><psi| + (r - u)(I - Pi_2)  <=  (1+d) |psi><psi| + (r - u) I,

where Pi_2 projects onto span{|0>, |w>}.

### Step 5: sum the shifted copies
Conjugating by a unitary preserves operator inequalities, and W I W^dagger = I. So

    S <= 2^-k [ (1+d) * sum over e1, e2 of |v_e1e2><v_e1e2|  +  V^2 (r - u) I ],   v_e1e2 = W_e1e2 psi.

For any vectors v_i, the operator sum |v_i><v_i| equals L L^dagger with L = [v_1 ... v_m]. It has the same nonzero eigenvalues as the Gram matrix L^dagger L = Gamma, where Gamma_ij = <v_i|v_j>. Hence

    lambda_max(S) <= 2^-k [ (1+d) lambda_max(Gamma) + V^2 (r - u) ].

This is the bound used when V^2 <= 4000, with lambda_max(Gamma) computed numerically from an explicit V^2 x V^2 matrix.

### Step 6: bound lambda_max(Gamma) by hand (used when V^2 > 4000)
Z^e2 |0...0> = |0...0> and X^e1 |0...0> = |e1>. Also Z^e2 |+...+> = H|e2>, with H the Hadamard on all qubits, and X^e1 H|e2> = H Z^e1 |e2> = (-1)^(e1.e2) H|e2>. So

    v_e1e2 = alpha ( |e1> + sigma H|e2> ),   sigma = (-1)^(e1.e2),

and, using <e|H|f> = 2^-k (-1)^(e.f),

    Gamma_(e1e2),(f1f2) = alpha^2 [ delta(e1,f1) + sigma sigma' delta(e2,f2) + 2^-k ( sigma' (-1)^(e1.f2) + sigma (-1)^(e2.f1) ) ].

- The first term is I_V (x) J_V, where J is the all-ones matrix. Its largest eigenvalue is V.
- The second term is D (J_V (x) I_V) D with D = diag(sigma). It is unitarily similar to J (x) I, so its largest eigenvalue is also V.
- Every entry of the third term has absolute value at most 2 * 2^-k. A symmetric matrix's largest eigenvalue is at most its largest absolute row sum, here at most 2 V^2 2^-k.

By Weyl's inequality (lambda_max of a sum is at most the sum of the lambda_max's):

    lambda_max(Gamma) <= alpha^2 ( 2V + 2V^2 2^-k ).

Finally, (1+d) alpha^2 = [2^(k+1)/(2^k+1)] * [2^k / (2(2^k+1))] = 2^(2k)/(2^k+1)^2, which gives the second line of the Claim. QED.

### What the bound covers, and what it does not
- **Covers:** any attack on one token, including attacks with helper qubits, complex or entangled measurements, unlimited computing power, and no noise. It also covers noisy attackers and key-independent noise on the token: a noiseless attacker can add that noise themselves, so it cannot help.
- **Does not cover:** several tokens with the same key, queries to the verifier, side channels, or keys that are not uniformly random.
- **Tightness:** the bound is about 2V/2^k. The best attack we found gets about 2V/2^k too: at n = 26, t = 1 it reaches 0.633% against a bound of 0.639%.

### Numerical check of each step
`stages/proof_checks.py` (part of `run_all.py`, output in `results/proof_checks.csv`) builds the matrices directly, and `tests/test_proof.py` asserts the same facts:
- **Step 1:** max |Q_xy - W Q_00 W^dagger| is 0 at n = 4, t = 1, and 1e-20 at t = 2.
- **Step 3:** RHS - Q_00 is positive semidefinite. Its smallest eigenvalue is +0.030 (n = 4, t = 1) and +0.266 (n = 4, t = 2).
- **Step 4:** the decomposition of G holds to 2e-16 at n = 4, 6 and 8.
- **The whole chain** (exact optimum <= lambda_max(S) <= Step 5 bound <= Step 6 bound):

| n, t | exact optimum | lambda_max(S) | Step 5 bound | Step 6 bound |
|---|---|---|---|---|
| 4, 1 | 0.971 | 3.306 | 3.661 | 4.671 |
| 6, 1 | 0.863 | 2.522 | 2.657 | 3.207 |
| 8, 1 | 0.687 | 1.549 | 1.592 | 1.838 |

At these small sizes the bound is above 1, so it is useless there. It becomes useful once 2V << 2^k, which is exactly the region Stages 4 and 5 use.
