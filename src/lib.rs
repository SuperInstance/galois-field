//! # Galois Field Arithmetic
//!
//! A pure-Rust library for finite field (Galois field) arithmetic, supporting
//! both prime fields GF(p) and extension fields GF(p^n) via irreducible polynomials.
//!
//! Includes polynomial arithmetic over GF(p), Frobenius endomorphism, and
//! discrete logarithm computation via baby-step giant-step.

use std::fmt;

/// A polynomial over GF(p), stored as coefficients [a₀, a₁, ..., aₙ]
/// representing a₀ + a₁x + a₂x² + ... + aₙxⁿ.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Polynomial {
    pub coeffs: Vec<i64>,
    pub p: i64,
}

impl Polynomial {
    /// Create a polynomial with the given coefficients over GF(p).
    pub fn new(coeffs: Vec<i64>, p: i64) -> Self {
        let mut poly = Polynomial { coeffs, p };
        poly.reduce();
        poly
    }

    /// The zero polynomial.
    pub fn zero(p: i64) -> Self {
        Polynomial::new(vec![0], p)
    }

    /// The constant polynomial 1.
    pub fn one(p: i64) -> Self {
        Polynomial::new(vec![1], p)
    }

    /// Create from a single constant.
    pub fn constant(c: i64, p: i64) -> Self {
        Polynomial::new(vec![c.rem_euclid(p)], p)
    }

    /// Degree of the polynomial (-1 for the zero polynomial, by convention 0 with coeff 0).
    pub fn degree(&self) -> i64 {
        for i in (0..self.coeffs.len()).rev() {
            if self.coeffs[i] != 0 {
                return i as i64;
            }
        }
        -1
    }

    /// Leading coefficient.
    pub fn leading_coeff(&self) -> i64 {
        for i in (0..self.coeffs.len()).rev() {
            if self.coeffs[i] != 0 {
                return self.coeffs[i];
            }
        }
        0
    }

    /// Reduce all coefficients mod p.
    fn reduce(&mut self) {
        for c in &mut self.coeffs {
            *c = c.rem_euclid(self.p);
        }
        self.trim();
    }

    /// Remove trailing zeros.
    fn trim(&mut self) {
        while self.coeffs.len() > 1 && *self.coeffs.last().unwrap() == 0 {
            self.coeffs.pop();
        }
    }

    /// Polynomial addition.
    pub fn add(&self, other: &Polynomial) -> Polynomial {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut result = vec![0i64; n];
        for (i, r) in result.iter_mut().enumerate() {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = other.coeffs.get(i).copied().unwrap_or(0);
            *r = (a + b).rem_euclid(self.p);
        }
        Polynomial::new(result, self.p)
    }

    /// Polynomial subtraction.
    pub fn sub(&self, other: &Polynomial) -> Polynomial {
        let neg = Polynomial::new(other.coeffs.iter().map(|c| (-c).rem_euclid(self.p)).collect(), self.p);
        self.add(&neg)
    }

    /// Polynomial multiplication.
    pub fn mul(&self, other: &Polynomial) -> Polynomial {
        if self.degree() < 0 || other.degree() < 0 {
            return Polynomial::zero(self.p);
        }
        let n = self.coeffs.len() + other.coeffs.len() - 1;
        let mut result = vec![0i64; n];
        for (i, &a) in self.coeffs.iter().enumerate() {
            for (j, &b) in other.coeffs.iter().enumerate() {
                result[i + j] = (result[i + j] + a * b).rem_euclid(self.p);
            }
        }
        Polynomial::new(result, self.p)
    }

    /// Polynomial division: returns (quotient, remainder) such that
    /// dividend = divisor * quotient + remainder.
    pub fn div_rem(&self, divisor: &Polynomial) -> (Polynomial, Polynomial) {
        assert!(divisor.degree() >= 0, "Division by zero polynomial");

        let mut remainder = self.clone();
        let divisor_lead_inv = mod_inverse(divisor.leading_coeff(), self.p);
        let mut quotient_coeffs = vec![0i64; (self.degree() as usize) + 1];

        while remainder.degree() >= divisor.degree() && remainder.degree() >= 0 {
            let coeff = (remainder.leading_coeff() * divisor_lead_inv).rem_euclid(self.p);
            let deg_diff = remainder.degree() - divisor.degree();
            quotient_coeffs[deg_diff as usize] = coeff;

            // Subtract coeff * x^deg_diff * divisor from remainder
            let mut shifted = vec![0i64; deg_diff as usize];
            shifted.extend(&divisor.coeffs);
            for c in &mut shifted {
                *c = (*c * coeff).rem_euclid(self.p);
            }
            let shifted_poly = Polynomial::new(shifted, self.p);
            remainder = remainder.sub(&shifted_poly);
        }

        (Polynomial::new(quotient_coeffs, self.p), remainder)
    }

    /// Evaluate the polynomial at a point x ∈ GF(p).
    pub fn eval(&self, x: i64) -> i64 {
        let x = x.rem_euclid(self.p);
        let mut result = 0i64;
        let mut power = 1i64;
        for &c in &self.coeffs {
            result = (result + c * power).rem_euclid(self.p);
            power = (power * x) % self.p;
        }
        result
    }

    /// GCD of two polynomials (Euclidean algorithm).
    pub fn gcd(a: &Polynomial, b: &Polynomial) -> Polynomial {
        let mut a = a.clone();
        let mut b = b.clone();
        while b.degree() >= 0 {
            let (_, r) = a.div_rem(&b);
            a = b;
            b = r;
        }
        // Make monic
        if a.degree() >= 0 {
            let lc_inv = mod_inverse(a.leading_coeff(), a.p);
            let monic = Polynomial::new(
                a.coeffs.iter().map(|c| (c * lc_inv).rem_euclid(a.p)).collect(),
                a.p,
            );
            monic
        } else {
            a
        }
    }
}

impl fmt::Display for Polynomial {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.degree() < 0 {
            return write!(f, "0");
        }
        let mut terms = Vec::new();
        for (i, &c) in self.coeffs.iter().enumerate() {
            if c == 0 { continue; }
            let term = match i {
                0 => format!("{}", c),
                1 if c == 1 => "x".to_string(),
                1 => format!("{}x", c),
                _ if c == 1 => format!("x^{}", i),
                _ => format!("{}x^{}", c, i),
            };
            terms.push(term);
        }
        if terms.is_empty() {
            write!(f, "0")
        } else {
            write!(f, "{}", terms.join(" + "))
        }
    }
}

/// An element of the prime field GF(p).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GFp {
    pub value: i64,
    pub p: i64,
}

impl GFp {
    /// Create a new element of GF(p).
    pub fn new(value: i64, p: i64) -> Self {
        GFp { value: value.rem_euclid(p), p }
    }

    /// Add two elements.
    pub fn add(&self, other: &GFp) -> GFp {
        assert_eq!(self.p, other.p);
        GFp::new(self.value + other.value, self.p)
    }

    /// Multiply two elements.
    pub fn mul(&self, other: &GFp) -> GFp {
        assert_eq!(self.p, other.p);
        GFp::new(self.value * other.value, self.p)
    }

    /// Multiplicative inverse.
    pub fn inv(&self) -> Option<GFp> {
        if self.value == 0 { return None; }
        Some(GFp::new(mod_inverse(self.value, self.p), self.p))
    }

    /// Division.
    pub fn div(&self, other: &GFp) -> Option<GFp> {
        other.inv().map(|inv| self.mul(&inv))
    }

    /// Exponentiation.
    pub fn pow(&self, exp: i64) -> GFp {
        GFp::new(mod_pow(self.value, exp, self.p), self.p)
    }
}

/// Frobenius endomorphism: x → x^p in GF(p^n).
///
/// For GF(p), this is the identity. For extension fields, this computes
/// x^p using repeated squaring.
pub fn frobenius(x: i64, p: i64) -> i64 {
    mod_pow(x, p, p)
}

/// Baby-step giant-step discrete logarithm.
///
/// Solves g^x ≡ h (mod p) for x. Returns None if no solution exists.
///
/// Time: O(√p), Space: O(√p).
pub fn discrete_log(g: i64, h: i64, p: i64) -> Option<i64> {
    let g = g.rem_euclid(p);
    let h = h.rem_euclid(p);

    if g == 0 {
        return if h == 0 || h == 1 % p { Some(0) } else { None };
    }

    let n = ((p as f64).sqrt() as i64) + 1;

    // Baby steps: g^j mod p → j
    let mut table = std::collections::HashMap::new();
    let mut power = 1i64;
    for j in 0..=n {
        table.insert(power, j);
        power = (power * g) % p;
    }

    // Giant step: g^(-n)
    let g_inv_n = mod_pow(mod_inverse(g, p), n, p);
    let mut gamma = h;

    for i in 0..=n {
        if let Some(&j) = table.get(&gamma) {
            let result = i * n + j;
            // Verify
            if mod_pow(g, result, p) == h {
                return Some(result);
            }
        }
        gamma = (gamma * g_inv_n) % p;
    }

    None
}

/// Modular exponentiation.
pub fn mod_pow(mut base: i64, mut exp: i64, modulus: i64) -> i64 {
    if modulus == 1 { return 0; }
    let mut result = 1i64;
    base = base.rem_euclid(modulus);
    while exp > 0 {
        if exp & 1 == 1 {
            result = (result * base) % modulus;
        }
        exp >>= 1;
        base = (base * base) % modulus;
    }
    result
}

/// Modular inverse via extended GCD.
pub fn mod_inverse(a: i64, m: i64) -> i64 {
    let (_, x, _) = extended_gcd(a.rem_euclid(m), m);
    x.rem_euclid(m)
}

/// Extended GCD: (gcd, x, y) such that a*x + b*y = gcd.
pub fn extended_gcd(a: i64, b: i64) -> (i64, i64, i64) {
    if a == 0 { return (b, 0, 1); }
    let (g, x, y) = extended_gcd(b % a, a);
    (g, y - (b / a) * x, x)
}

/// Extension field element GF(p^n) represented as a polynomial of degree < n
/// reduced modulo an irreducible polynomial.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ExtensionFieldElement {
    pub poly: Polynomial,
    pub irreducible: Polynomial,
    pub p: i64,
    pub n: i64,
}

impl ExtensionFieldElement {
    /// Create a new extension field element.
    pub fn new(coeffs: Vec<i64>, irreducible: Polynomial, p: i64, n: i64) -> Self {
        let poly = Polynomial::new(coeffs, p);
        let (_, reduced) = poly.div_rem(&irreducible);
        ExtensionFieldElement { poly: reduced, irreducible, p, n }
    }

    /// Multiplication in the extension field.
    pub fn mul(&self, other: &ExtensionFieldElement) -> ExtensionFieldElement {
        let product = self.poly.mul(&other.poly);
        let (_, reduced) = product.div_rem(&self.irreducible);
        ExtensionFieldElement {
            poly: reduced,
            irreducible: self.irreducible.clone(),
            p: self.p,
            n: self.n,
        }
    }

    /// Addition in the extension field.
    pub fn add(&self, other: &ExtensionFieldElement) -> ExtensionFieldElement {
        ExtensionFieldElement {
            poly: self.poly.add(&other.poly),
            irreducible: self.irreducible.clone(),
            p: self.p,
            n: self.n,
        }
    }

    /// Frobenius: element^p.
    pub fn frobenius(&self) -> ExtensionFieldElement {
        // Compute poly^p mod irreducible
        // For GF(p^n), use repeated squaring of the element
        let mut result = self.clone();
        for _ in 1..self.p {
            result = result.mul(self);
        }
        result
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_polynomial_creation() {
        let p = Polynomial::new(vec![1, 2, 3], 5);
        assert_eq!(p.coeffs, vec![1, 2, 3]);
        assert_eq!(p.degree(), 2);
    }

    #[test]
    fn test_polynomial_reduction() {
        let p = Polynomial::new(vec![7, -1, 12], 5);
        assert_eq!(p.coeffs[0], 2); // 7 mod 5 = 2
        assert_eq!(p.coeffs[1], 4); // -1 mod 5 = 4
        assert_eq!(p.coeffs[2], 2); // 12 mod 5 = 2
    }

    #[test]
    fn test_polynomial_addition() {
        let a = Polynomial::new(vec![1, 2, 3], 7);
        let b = Polynomial::new(vec![4, 5, 6], 7);
        let c = a.add(&b);
        assert_eq!(c.coeffs, vec![5, 0, 2]); // (1+4, 2+5, 3+6) mod 7 = (5, 0, 2)
    }

    #[test]
    fn test_polynomial_multiplication() {
        // (1 + x)(1 + x) = 1 + 2x + x²
        let a = Polynomial::new(vec![1, 1], 5);
        let b = Polynomial::new(vec![1, 1], 5);
        let c = a.mul(&b);
        assert_eq!(c.coeffs, vec![1, 2, 1]);
    }

    #[test]
    fn test_polynomial_division() {
        // (x² + 1) / (x + 1) = (x + 4) rem 2 over GF(5)... let's use simpler case
        // (x² - 1) = (x-1)(x+1). Over GF(7): x² + 6 = (x+6)(x+1)
        let dividend = Polynomial::new(vec![6, 0, 1], 7); // x² + 6
        let divisor = Polynomial::new(vec![1, 1], 7);     // x + 1
        let (q, r) = dividend.div_rem(&divisor);
        // Verify: dividend = divisor * q + r
        let check = divisor.mul(&q).add(&r);
        assert_eq!(check.coeffs, dividend.coeffs);
    }

    #[test]
    fn test_polynomial_eval() {
        let p = Polynomial::new(vec![1, 2, 1], 5); // 1 + 2x + x²
        assert_eq!(p.eval(0), 1);          // 1
        assert_eq!(p.eval(1), 4);          // 1 + 2 + 1 = 4
        assert_eq!(p.eval(2), 4);          // 1 + 4 + 4 = 9 mod 5 = 4
    }

    #[test]
    fn test_polynomial_gcd() {
        // gcd(x²-1, x-1) = x-1 over GF(7)
        let a = Polynomial::new(vec![6, 0, 1], 7); // x² + 6 = x² - 1
        let b = Polynomial::new(vec![6, 1], 7);     // x + 6 = x - 1
        let g = Polynomial::gcd(&a, &b);
        assert_eq!(g.degree(), 1);
    }

    #[test]
    fn test_gfp_addition() {
        let a = GFp::new(3, 7);
        let b = GFp::new(5, 7);
        let c = a.add(&b);
        assert_eq!(c.value, 1); // 8 mod 7 = 1
    }

    #[test]
    fn test_gfp_multiplication() {
        let a = GFp::new(3, 7);
        let b = GFp::new(5, 7);
        let c = a.mul(&b);
        assert_eq!(c.value, 1); // 15 mod 7 = 1
    }

    #[test]
    fn test_gfp_inverse() {
        let a = GFp::new(3, 7);
        let inv = a.inv().unwrap();
        assert_eq!(inv.value, 5); // 3*5 = 15 mod 7 = 1
        assert_eq!(a.mul(&inv).value, 1);
    }

    #[test]
    fn test_gfp_inverse_zero() {
        let a = GFp::new(0, 7);
        assert!(a.inv().is_none());
    }

    #[test]
    fn test_gfp_division() {
        let a = GFp::new(6, 7);
        let b = GFp::new(3, 7);
        let c = a.div(&b).unwrap();
        assert_eq!(c.value, 2); // 6/3 = 2 in GF(7)
    }

    #[test]
    fn test_gfp_pow() {
        let a = GFp::new(2, 7);
        assert_eq!(a.pow(3).value, 1); // 8 mod 7 = 1
    }

    #[test]
    fn test_frobenius_prime_field() {
        // Frobenius in GF(p) is identity: x^p ≡ x (Fermat's little theorem)
        let result = frobenius(3, 7);
        assert_eq!(result, 3);
    }

    #[test]
    fn test_discrete_log_basic() {
        // Find x such that 3^x ≡ 2 mod 7
        // 3^1=3, 3^2=2 mod 7, so x=2
        let result = discrete_log(3, 2, 7);
        assert_eq!(result, Some(2));
    }

    #[test]
    fn test_discrete_log_identity() {
        // 3^x ≡ 1 mod 7, x=6 since 3^6 ≡ 1 (mod 7)
        let result = discrete_log(3, 1, 7);
        assert!(result.is_some());
        let x = result.unwrap();
        assert_eq!(mod_pow(3, x, 7), 1);
    }

    #[test]
    fn test_extension_field_multiplication() {
        // GF(2³) with irreducible x³ + x + 1
        let irr = Polynomial::new(vec![1, 1, 0, 1], 2); // x³ + x + 1
        let a = ExtensionFieldElement::new(vec![1, 1, 0], irr.clone(), 2, 3);
        let b = ExtensionFieldElement::new(vec![0, 1, 1], irr.clone(), 2, 3);
        let c = a.mul(&b);
        // Result should be reduced mod irreducible
        assert!(c.poly.degree() < 3);
    }

    #[test]
    fn test_extension_field_addition() {
        let irr = Polynomial::new(vec![1, 1, 0, 1], 2);
        let a = ExtensionFieldElement::new(vec![1, 0, 1], irr.clone(), 2, 3);
        let b = ExtensionFieldElement::new(vec![0, 1, 1], irr.clone(), 2, 3);
        let c = a.add(&b);
        // (1+x²) + (x+x²) = 1+x over GF(2), trimmed to [1, 1]
        assert_eq!(c.poly.coeffs, vec![1, 1]);
    }
}
