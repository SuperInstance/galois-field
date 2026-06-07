# galois-field

A pure-Rust library for **Galois field (finite field) arithmetic**, supporting both
prime fields GF(p) and extension fields GF(p^n) via irreducible polynomial reduction.

## Why This Matters

Finite fields are fundamental to modern algebra, coding theory, and cryptography.
Reed-Solomon codes, AES (Rijndael), elliptic curve cryptography, and BCH codes all
rely on arithmetic in GF(2⁸), GF(p), or GF(p^n). Understanding how finite fields
work — addition, multiplication, inversion, and the Frobenius map — is essential for
anyone working in error-correcting codes, symmetric cryptography, or algebraic number
theory.

This library provides clean, well-tested implementations of these operations with
polynomial arithmetic as a first-class citizen.

## Features

- **GF(p) prime field**: add, mul, inv, div, pow
- **Polynomial arithmetic over GF(p)**: add, sub, mul, div_rem, eval, gcd
- **GF(p^n) extension fields**: elements as polynomials mod an irreducible
- **Frobenius endomorphism**: x → x^p (identity in prime fields)
- **Discrete logarithm**: baby-step giant-step algorithm for GF(p) multiplicative group
- **Modular arithmetic helpers**: mod_pow, mod_inverse, extended_gcd

## Mathematical Background

### Prime Fields GF(p)

A prime field GF(p) is the set {0, 1, ..., p-1} with addition and multiplication
modulo p. Every nonzero element has a multiplicative inverse (since p is prime).

**Key property**: The multiplicative group GF(p)* is cyclic of order p-1.

### Extension Fields GF(p^n)

To construct GF(p^n) for n > 1, we need an **irreducible polynomial** f(x) of
degree n over GF(p). Elements are polynomials of degree < n with coefficients in
GF(p), and arithmetic is done modulo f(x).

Example: GF(2³) with f(x) = x³ + x + 1. Elements are polynomials a₀ + a₁x + a₂x²
where each aᵢ ∈ {0, 1}.

### Polynomial Arithmetic

Polynomials over GF(p) support:

- **Addition**: coefficient-wise, mod p
- **Multiplication**: convolution of coefficients, mod p
- **Division**: polynomial long division, yielding quotient and remainder
- **GCD**: Euclidean algorithm for polynomials

### Frobenius Endomorphism

The map σ: x → x^p is a field automorphism of GF(p^n). In GF(p), it's the identity
by Fermat's Little Theorem: a^p ≡ a (mod p).

For GF(p^n), σ generates the Galois group Gal(GF(p^n)/GF(p)), which is cyclic of
order n. The fixed points of σ^n are exactly GF(p).

### Discrete Logarithm

Given a generator g of a cyclic group and an element h, the discrete logarithm
problem is to find x such that g^x = h.

The **baby-step giant-step** algorithm solves this in O(√N) time and space:

1. **Baby steps**: Compute and store g^j for j = 0, 1, ..., ⌈√N⌉
2. **Giant steps**: For i = 0, 1, ..., ⌈√N⌉, check if h · g^(-in) is in the table
3. If found, x = in + j

## Usage

```toml
[dependencies]
galois-field = "0.1.0"
```

### Prime Field Arithmetic

```rust
use galois_field::GFp;

let a = GFp::new(3, 7);
let b = GFp::new(5, 7);

// Arithmetic
assert_eq!(a.add(&b).value, 1);     // 3 + 5 = 8 ≡ 1 (mod 7)
assert_eq!(a.mul(&b).value, 1);     // 3 × 5 = 15 ≡ 1 (mod 7)

// Inverse and division
let inv = a.inv().unwrap();         // 3⁻¹ ≡ 5 (mod 7)
assert_eq!(a.mul(&inv).value, 1);

let quotient = GFp::new(6, 7).div(&GFp::new(3, 7)).unwrap();
assert_eq!(quotient.value, 2);      // 6 / 3 = 2

// Exponentiation
assert_eq!(GFp::new(2, 7).pow(3).value, 1);  // 2³ = 8 ≡ 1 (mod 7)
```

### Polynomial Arithmetic

```rust
use galois_field::Polynomial;

// Polynomials over GF(5)
let a = Polynomial::new(vec![1, 2, 1], 5);  // 1 + 2x + x²
let b = Polynomial::new(vec![1, 1], 5);      // 1 + x

// (1 + 2x + x²) = (1 + x)²
let c = b.mul(&b);
assert_eq!(c.coeffs, vec![1, 2, 1]);

// Division
let (q, r) = a.div_rem(&b);
let remainder = a.sub(&b.mul(&q));
assert_eq!(r.coeffs, remainder.coeffs);

// Evaluation
assert_eq!(a.eval(2), 1 + 4 + 4);  // = 9 mod 5 = 4

// GCD
let g = Polynomial::gcd(&a, &b);
```

### Extension Field GF(p^n)

```rust
use galois_field::{Polynomial, ExtensionFieldElement};

// GF(2³) with irreducible polynomial x³ + x + 1
let irr = Polynomial::new(vec![1, 1, 0, 1], 2);  // 1 + x + x³

let a = ExtensionFieldElement::new(vec![1, 1, 0], irr.clone(), 2, 3);
let b = ExtensionFieldElement::new(vec![0, 1, 1], irr.clone(), 2, 3);

let sum = a.add(&b);
let product = a.mul(&b);
```

### Discrete Logarithm

```rust
use galois_field::discrete_log;

// Find x such that 3^x ≡ 2 (mod 7)
let x = discrete_log(3, 2, 7);
assert_eq!(x, Some(2));  // 3² = 9 ≡ 2 (mod 7)
```

## API Reference

| Type/Function | Description |
|---|---|
| `Polynomial` | Polynomial over GF(p) |
| `Polynomial::add/mul/sub` | Arithmetic |
| `Polynomial::div_rem` | Division with remainder |
| `Polynomial::eval(x)` | Evaluate at point x |
| `Polynomial::gcd(a, b)` | Polynomial GCD |
| `GFp` | Element of prime field GF(p) |
| `GFp::add/mul/inv/div/pow` | Field operations |
| `ExtensionFieldElement` | Element of GF(p^n) |
| `frobenius(x, p)` | Frobenius map x → x^p |
| `discrete_log(g, h, p)` | Baby-step giant-step |
| `mod_pow/mod_inverse` | Modular arithmetic |

## Testing

```bash
cargo test
```

## License

MIT License. See [LICENSE](LICENSE) for details.
