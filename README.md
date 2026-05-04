# NumQ - Numerical Methods in Rust

A comprehensive Rust implementation of essential numerical methods used in computational mathematics and scientific computing.

## 📋 Contents

This project implements the following numerical methods in separate, well-organized modules:

### Root Finding Methods

#### 1. **Bisection Method** (`src/bisection.rs`)
- **Purpose**: Finds roots of continuous functions by repeatedly halving intervals
- **Advantages**: Guaranteed to converge, simple and robust
- **Disadvantages**: Slower convergence compared to other methods
- **Use Case**: When certainty of convergence is needed
- **Time Complexity**: O(log n) iterations for given tolerance
- **Example**: Finding root of f(x) = x² - 4 in interval [1, 3]

```rust
let f = |x: f64| x * x - 4.0;
let root = bisection(f, 1.0, 3.0, 1e-6, 100)?;
// Returns approximately 2.0
```

#### 2. **Regula Falsi (False Position)** (`src/regula_falsi.rs`)
- **Purpose**: Similar to bisection but uses linear interpolation
- **Advantages**: Faster convergence than bisection
- **Disadvantages**: Can be slower than Newton-Raphson
- **Use Case**: When derivative is not available or discontinuous
- **Time Complexity**: O(log n) iterations but with faster rate
- **Example**: Finding root of f(x) = x³ - 2 in [1, 2]

```rust
let f = |x: f64| x * x * x - 2.0;
let root = regula_falsi(f, 1.0, 2.0, 1e-6, 100)?;
// Returns approximately 1.26
```

#### 3. **Newton-Raphson Method** (`src/newton_raphson.rs`)
- **Purpose**: Uses derivative information for faster root finding
- **Advantages**: Fastest convergence (quadratic convergence)
- **Disadvantages**: Requires derivative, may diverge with poor initial guess
- **Use Case**: When derivative is available and initial guess is close to root
- **Time Complexity**: O(log log n) - superlinear convergence
- **Features**:
  - `newton_raphson()`: Requires explicit derivative function
  - `newton_raphson_approx()`: Uses finite differences when derivative unavailable

```rust
let f = |x: f64| x * x - 7.0;
let df = |x: f64| 2.0 * x;
let root = newton_raphson(f, df, 1.0, 1e-6, 100)?;
// Returns approximately 2.646

// Or with automatic derivative approximation
let root = newton_raphson_approx(f, 1.0, 1e-6, 100)?;
```

### Linear System Solvers

#### 4. **Jacobi Method** (`src/jacobi.rs`)
- **Purpose**: Iterative method for solving linear systems Ax = b
- **Advantages**: Parallelizable, simple implementation
- **Disadvantages**: Slower convergence than Gauss-Seidel
- **Convergence**: Requires matrix to be diagonally dominant
- **Use Case**: Large sparse systems, parallel computing
- **Time Complexity**: O(n² × iterations)

```rust
let a = vec![vec![4.0, 1.0], vec![1.0, 3.0]];
let b = vec![8.0, 9.0];
let initial_guess = vec![0.0, 0.0];
let solution = jacobi(&a, &b, &initial_guess, 1e-6, 100)?;
// Returns approximately [2.0, 0.0]
```

#### 5. **Gauss-Seidel Method** (`src/gauss_seidel.rs`)
- **Purpose**: Improved version of Jacobi using updated values immediately
- **Advantages**: Faster convergence than Jacobi (usually 2x faster)
- **Disadvantages**: Not easily parallelizable
- **Convergence**: Requires diagonally dominant matrix
- **Use Case**: Sequential computing, need faster convergence
- **Time Complexity**: O(n² × iterations) with smaller iteration count

```rust
let a = vec![vec![4.0, 1.0], vec![1.0, 3.0]];
let b = vec![8.0, 9.0];
let initial_guess = vec![0.0, 0.0];
let solution = gauss_seidel(&a, &b, &initial_guess, 1e-6, 100)?;
// Returns approximately [2.0, 0.0]
```

#### 6. **Gauss Elimination with Partial Pivoting** (`src/gauss_elimination.rs`)
- **Purpose**: Direct method for solving linear systems
- **Advantages**: Exact solution (within floating point precision), no iteration needed
- **Disadvantages**: O(n³) complexity, not suitable for very large systems
- **Convergence**: Direct method - guaranteed solution if matrix is non-singular
- **Use Case**: Small to medium-sized systems, when exact solution is needed
- **Time Complexity**: O(n³)
- **Features**: Partial pivoting for numerical stability

```rust
let a = vec![
    vec![2.0, 1.0, -1.0],
    vec![-3.0, -1.0, 2.0],
    vec![-2.0, 1.0, 2.0],
];
let b = vec![8.0, -11.0, -3.0];
let solution = gauss_elimination(&a, &b)?;
// Returns exact solution
```

### Interpolation Methods

#### 7. **Newton Forward Difference Formula** (`src/newton_forward.rs`)
- **Purpose**: Polynomial interpolation using forward differences
- **Advantages**: Efficient for equally spaced points, good near the beginning of table
- **Disadvantages**: Requires equally spaced points
- **Use Case**: Interpolating near the start of data points
- **Formula**: Uses forward difference table and binomial coefficients
- **Time Complexity**: O(n²) preprocessing, O(n) per interpolation

```rust
let x_vals = vec![0.0, 1.0, 2.0, 3.0];
let y_vals = vec![1.0, 2.0, 5.0, 10.0];
let nfd = NewtonForwardDifference::new(x_vals, y_vals)?;
let y_at_1_5 = nfd.interpolate(1.5)?;
```

#### 8. **Newton Backward Difference Formula** (`src/newton_backward.rs`)
- **Purpose**: Polynomial interpolation using backward differences
- **Advantages**: Efficient for equally spaced points, good near the end of table
- **Disadvantages**: Requires equally spaced points
- **Use Case**: Interpolating near the end of data points
- **Formula**: Uses backward difference table from the end
- **Time Complexity**: O(n²) preprocessing, O(n) per interpolation

```rust
let x_vals = vec![0.0, 1.0, 2.0, 3.0];
let y_vals = vec![1.0, 2.0, 5.0, 10.0];
let nbd = NewtonBackwardDifference::new(x_vals, y_vals)?;
let y_at_2_5 = nbd.interpolate(2.5)?;
```

## 🚀 Quick Start

### Prerequisites
- Rust 1.56 or later
- Cargo (comes with Rust)

### Installation

```bash
git clone <repository-url>
cd NumQ
```

### Building the Project

```bash
cargo build --release
```

### Running Examples

```bash
cargo run
```

This will execute examples for all 8 numerical methods with sample data.

### Running Tests

```bash
cargo test
```

To run tests with output:

```bash
cargo test -- --nocapture
```

## 📚 Project Structure

```
NumQ/
├── Cargo.toml                    # Project manifest
├── src/
│   ├── main.rs                   # Main entry point with examples
│   ├── bisection.rs              # Bisection method
│   ├── regula_falsi.rs           # Regula Falsi method
│   ├── newton_raphson.rs         # Newton-Raphson method
│   ├── jacobi.rs                 # Jacobi iteration method
│   ├── gauss_seidel.rs          # Gauss-Seidel method
│   ├── gauss_elimination.rs      # Gauss elimination with pivoting
│   ├── newton_forward.rs         # Newton forward difference interpolation
│   └── newton_backward.rs        # Newton backward difference interpolation
└── README.md                     # This file
```

## 🔧 Usage Examples

### Example 1: Finding a Square Root using Bisection

```rust
use numq::bisection::bisection;

fn main() {
    // Find √16 (root of x² - 16 = 0)
    let f = |x: f64| x * x - 16.0;
    match bisection(f, 3.0, 5.0, 1e-10, 100) {
        Some(root) => println!("√16 ≈ {}", root),
        None => println!("Failed to find root"),
    }
}
```

### Example 2: Solving a Linear System with Gauss-Seidel

```rust
use numq::gauss_seidel::gauss_seidel;

fn main() {
    // 3x + y = 5
    // x + 2y = 5
    let a = vec![vec![3.0, 1.0], vec![1.0, 2.0]];
    let b = vec![5.0, 5.0];
    let guess = vec![0.0, 0.0];
    
    match gauss_seidel(&a, &b, &guess, 1e-6, 100) {
        Some(solution) => println!("x = {}, y = {}", solution[0], solution[1]),
        None => println!("Failed to solve system"),
    }
}
```

### Example 3: Interpolation with Newton Forward Difference

```rust
use numq::newton_forward::NewtonForwardDifference;

fn main() {
    // Known data points
    let x = vec![1.0, 2.0, 3.0, 4.0];
    let y = vec![1.0, 4.0, 9.0, 16.0]; // y = x²
    
    let interpolator = NewtonForwardDifference::new(x, y).unwrap();
    let value_at_2_5 = interpolator.interpolate(2.5).unwrap();
    println!("f(2.5) ≈ {}", value_at_2_5); // Should be close to 6.25
}
```

## 📊 Comparison Table

| Method | Type | Convergence | Pros | Cons |
|--------|------|-------------|------|------|
| Bisection | Root | Linear | Robust, guaranteed | Slow |
| Regula Falsi | Root | Super-linear | Faster than bisection | Still slow |
| Newton-Raphson | Root | Quadratic | Fastest | Needs derivative, may diverge |
| Jacobi | Linear System | Linear | Parallelizable | Slow |
| Gauss-Seidel | Linear System | Linear | 2x faster than Jacobi | Sequential |
| Gauss Elimination | Linear System | Direct | Exact solution | O(n³) |
| Newton Forward | Interpolation | - | Efficient for start | Needs equal spacing |
| Newton Backward | Interpolation | - | Efficient for end | Needs equal spacing |

## 🎯 Applications

### Engineering
- Circuit analysis (solving nonlinear equations)
- Heat transfer simulations
- Structural analysis

### Science
- Root finding in physics equations
- Interpolation of experimental data
- Solving differential equations

### Finance
- Option pricing (Newton-Raphson for implied volatility)
- Risk calculations

### Data Science
- Interpolating missing data points
- Solving optimization problems

## 🧪 Testing

Each module includes unit tests. Run them with:

```bash
cargo test
```

Example test output:
```
running 8 tests
test bisection::tests::test_bisection ... ok
test regula_falsi::tests::test_regula_falsi ... ok
test newton_raphson::tests::test_newton_raphson ... ok
...
test result: ok. 8 passed
```

## 📖 Mathematical References

- **Bisection Method**: Classic bracketing method, guaranteed convergence rate
- **Regula Falsi**: Linear interpolation-based root finding
- **Newton-Raphson**: Uses Taylor series expansion
- **Jacobi Method**: Simultaneous displacement method for linear systems
- **Gauss-Seidel**: Successive displacement method (improved Jacobi)
- **Gauss Elimination**: LU decomposition-based direct solver
- **Newton Difference Formulas**: Finite difference approximations of derivatives

## ⚠️ Important Notes

### Numerical Stability
- Watch for overflow/underflow with very large or small numbers
- Use appropriate tolerance levels (1e-6 to 1e-12 typically)
- Consider matrix conditioning for linear systems

### Convergence Criteria
- **Bisection**: Guaranteed but slow
- **Newton-Raphson**: Fast but not always convergent
- **Jacobi/Gauss-Seidel**: Depends on matrix properties
- **Gauss Elimination**: Direct method, no iteration

### When to Use Each Method

| Scenario | Recommendation |
|----------|-----------------|
| No derivative, guaranteed convergence needed | Bisection |
| Faster than bisection, no derivative | Regula Falsi |
| Fast root finding with derivative | Newton-Raphson |
| Huge sparse matrix, parallelizable | Jacobi |
| Large system, sequential, faster than Jacobi | Gauss-Seidel |
| Small/medium dense system | Gauss Elimination |
| Interpolate equally-spaced points (start) | Newton Forward |
| Interpolate equally-spaced points (end) | Newton Backward |

## 🤝 Contributing

Contributions are welcome! Feel free to:
- Add more numerical methods
- Optimize existing implementations
- Add more comprehensive examples
- Improve documentation

## 📄 License

This project is open source and available under the MIT License.

## 👨‍💻 Author

Created as a comprehensive educational resource for numerical methods in Rust.

---

**Happy Computing!** 🚀

For questions or issues, please open an issue on the repository.
