// Polynomial Recovery with BigInt Fractions (Print Constant Term Only)
// Run: node solution.js < test.json

const fs = require("fs");

// ---- Fraction class with BigInt ----
class Fraction {
  constructor(num, den = 1n) {
    if (den === 0n) throw new Error("Denominator cannot be zero");
    if (den < 0n) { num = -num; den = -den; }
    const g = gcd(num, den);
    this.num = num / g;
    this.den = den / g;
  }

  add(other) {
    return new Fraction(
      this.num * other.den + other.num * this.den,
      this.den * other.den
    );
  }
  sub(other) {
    return new Fraction(
      this.num * other.den - other.num * this.den,
      this.den * other.den
    );
  }
  mul(other) {
    return new Fraction(this.num * other.num, this.den * other.den);
  }
  div(other) {
    return new Fraction(this.num * other.den, this.den * other.num);
  }
  toString() {
    if (this.den === 1n) return this.num.toString();
    return `${this.num.toString()}/${this.den.toString()}`;
  }
}

function gcd(a, b) {
  a = a < 0n ? -a : a;
  b = b < 0n ? -b : b;
  while (b !== 0n) {
    [a, b] = [b, a % b];
  }
  return a;
}

// ---- Convert base string to BigInt (supports negative) ----
function baseToBigInt(value, base) {
  const digits = "0123456789abcdefghijklmnopqrstuvwxyz";

  let negative = false;
  if (value[0] === '-') {
    negative = true;
    value = value.slice(1);
  }

  let result = 0n;
  for (let ch of value.toLowerCase()) {
    const d = BigInt(digits.indexOf(ch));
    if (d < 0n || d >= BigInt(base)) {
      throw new Error(`Invalid digit '${ch}' for base ${base}`);
    }
    result = result * BigInt(base) + d;
  }

  return negative ? -result : result;
}

// ---- Gaussian elimination with Fractions ----
function solveLinearSystem(matrix, rhs) {
  const n = matrix.length;

  // Forward elimination
  for (let i = 0; i < n; i++) {
    // Find pivot
    let pivot = i;
    for (let j = i; j < n; j++) {
      if (!(matrix[j][i].num === 0n)) {
        pivot = j;
        break;
      }
    }
    if (pivot !== i) {
      [matrix[i], matrix[pivot]] = [matrix[pivot], matrix[i]];
      [rhs[i], rhs[pivot]] = [rhs[pivot], rhs[i]];
    }

    const diag = matrix[i][i];
    if (diag.num === 0n) throw new Error("Singular matrix");

    // Normalize row
    for (let j = i; j < n; j++) {
      matrix[i][j] = matrix[i][j].div(diag);
    }
    rhs[i] = rhs[i].div(diag);

    // Eliminate below
    for (let j = i + 1; j < n; j++) {
      const factor = matrix[j][i];
      if (factor.num === 0n) continue;
      for (let k = i; k < n; k++) {
        matrix[j][k] = matrix[j][k].sub(factor.mul(matrix[i][k]));
      }
      rhs[j] = rhs[j].sub(factor.mul(rhs[i]));
    }
  }

  // Back substitution
  const x = Array(n);
  for (let i = n - 1; i >= 0; i--) {
    let sum = rhs[i];
    for (let j = i + 1; j < n; j++) {
      sum = sum.sub(matrix[i][j].mul(x[j]));
    }
    x[i] = sum; // already normalized
  }
  return x;
}

// ---- Main ----
function main() {
  const input = fs.readFileSync(0, "utf8");
  const data = JSON.parse(input);

  const k = data.keys.k;
  const m = k - 1;

  // Collect points
  const points = [];
  for (const key of Object.keys(data)) {
    if (key === "keys") continue;
    const x = BigInt(key);
    const base = parseInt(data[key].base);
    const y = baseToBigInt(data[key].value, base);
    points.push([x, y]);
  }

  // Pick first k points
  const chosen = points.slice(0, k);

  // Build Vandermonde matrix with Fractions
  const matrix = [];
  const rhs = [];
  for (const [x, y] of chosen) {
    const row = [];
    let term = 1n;
    for (let power = 0; power <= m; power++) {
      row.push(new Fraction(term));
      term *= x;
    }
    matrix.push(row);
    rhs.push(new Fraction(y));
  }

  // Solve
  const coeffs = solveLinearSystem(matrix, rhs);

  // Print only constant term (a0)
  console.log(coeffs[0].toString());
}

main();
