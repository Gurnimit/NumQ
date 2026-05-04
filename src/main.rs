mod bisection;
mod regula_falsi;
mod newton_raphson;
mod jacobi;
mod gauss_seidel;
mod gauss_elimination;
mod newton_forward;
mod newton_backward;

use bisection::*;
use gauss_elimination::*;
use gauss_seidel::*;
use jacobi::*;
use newton_backward::NewtonBackwardDifference;
use newton_forward::NewtonForwardDifference;
use newton_raphson::{newton_raphson, newton_raphson_approx};
use regula_falsi::*;

fn main() {
    println!("╔══════════════════════════════════════════════════════════════╗");
    println!("║          Numerical Methods Implementation in Rust            ║");
    println!("╚══════════════════════════════════════════════════════════════╝\n");

    // 1. Bisection Method
    println!("1️⃣  BISECTION METHOD");
    println!("─────────────────────────────────────────────────────────────");
    println!("Finding root of f(x) = x² - 4 in [1, 3]\n");
    let f1 = |x: f64| x * x - 4.0;
    if let Some(root) = bisection(f1, 1.0, 3.0, 1e-6, 100) {
        println!("✓ Root found: {:.6}", root);
        println!("✓ Verification: f({:.6}) = {:.6}\n", root, f1(root));
    }

    // 2. Regula Falsi Method
    println!("2️⃣  REGULA FALSI (FALSE POSITION) METHOD");
    println!("─────────────────────────────────────────────────────────────");
    println!("Finding root of f(x) = x³ - 2 in [1, 2]\n");
    let f2 = |x: f64| x * x * x - 2.0;
    if let Some(root) = regula_falsi(f2, 1.0, 2.0, 1e-6, 100) {
        println!("✓ Root found: {:.6}", root);
        println!("✓ Verification: f({:.6}) = {:.6}\n", root, f2(root));
    }

    // 3. Newton-Raphson Method
    println!("3️⃣  NEWTON-RAPHSON METHOD");
    println!("─────────────────────────────────────────────────────────────");
    println!("Finding root of f(x) = x² - 7 with f'(x) = 2x\n");
    let f3 = |x: f64| x * x - 7.0;
    let df3 = |x: f64| 2.0 * x;
    if let Some(root) = newton_raphson(f3, df3, 1.0, 1e-6, 100) {
        println!("✓ Root found: {:.6}", root);
        println!("✓ Verification: f({:.6}) = {:.6}", root, f3(root));
    }
    
    // Newton-Raphson without explicit derivative
    println!("  \n  Using numerical differentiation:");
    if let Some(root_approx) = newton_raphson_approx(f3, 1.0, 1e-6, 100) {
        println!("✓ Root found (approximate): {:.6}\n", root_approx);
    }

    // 4. Jacobi Method
    println!("4️⃣  JACOBI METHOD (Iterative Linear System Solver)");
    println!("─────────────────────────────────────────────────────────────");
    println!("Solving system: 4x + y = 8, x + 3y = 9\n");
    let a_jacobi = vec![vec![4.0, 1.0], vec![1.0, 3.0]];
    let b_jacobi = vec![8.0, 9.0];
    let initial_guess = vec![0.0, 0.0];
    if let Some(solution) = jacobi(&a_jacobi, &b_jacobi, &initial_guess, 1e-6, 100) {
        println!("✓ Solution found:");
        for (i, &val) in solution.iter().enumerate() {
            println!("  x[{}] = {:.6}", i, val);
        }
        println!();
    }

    // 5. Gauss-Seidel Method
    println!("5️⃣  GAUSS-SEIDEL METHOD (Improved Iterative Solver)");
    println!("─────────────────────────────────────────────────────────────");
    println!("Solving system: 4x + y = 8, x + 3y = 9\n");
    let a_gs = vec![vec![4.0, 1.0], vec![1.0, 3.0]];
    let b_gs = vec![8.0, 9.0];
    let initial_guess_gs = vec![0.0, 0.0];
    if let Some(solution) = gauss_seidel(&a_gs, &b_gs, &initial_guess_gs, 1e-6, 100) {
        println!("✓ Solution found:");
        for (i, &val) in solution.iter().enumerate() {
            println!("  x[{}] = {:.6}", i, val);
        }
        println!();
    }

    // 6. Gauss Elimination Method
    println!("6️⃣  GAUSS ELIMINATION METHOD (Direct Solver)");
    println!("─────────────────────────────────────────────────────────────");
    println!("Solving system: 2x + y - z = 8, -3x - y + 2z = -11, -2x + y + 2z = -3\n");
    let a_ge = vec![
        vec![2.0, 1.0, -1.0],
        vec![-3.0, -1.0, 2.0],
        vec![-2.0, 1.0, 2.0],
    ];
    let b_ge = vec![8.0, -11.0, -3.0];
    if let Some(solution) = gauss_elimination(&a_ge, &b_ge) {
        println!("✓ Solution found:");
        for (i, &val) in solution.iter().enumerate() {
            println!("  x[{}] = {:.6}", i, val);
        }
        println!();
    }

    // 7. Newton Forward Difference
    println!("7️⃣  NEWTON FORWARD DIFFERENCE INTERPOLATION");
    println!("─────────────────────────────────────────────────────────────");
    println!("Interpolating data points: (0,1), (1,2), (2,5), (3,10)\n");
    let x_vals = vec![0.0, 1.0, 2.0, 3.0];
    let y_vals = vec![1.0, 2.0, 5.0, 10.0];
    if let Some(nfd) = NewtonForwardDifference::new(x_vals, y_vals) {
        for x in [0.5, 1.5, 2.5] {
            if let Some(y) = nfd.interpolate(x) {
                println!("✓ f({:.1}) ≈ {:.6}", x, y);
            }
        }
        println!();
    }

    // 8. Newton Backward Difference
    println!("8️⃣  NEWTON BACKWARD DIFFERENCE INTERPOLATION");
    println!("─────────────────────────────────────────────────────────────");
    println!("Interpolating data points: (0,1), (1,2), (2,5), (3,10)\n");
    let x_vals_bwd = vec![0.0, 1.0, 2.0, 3.0];
    let y_vals_bwd = vec![1.0, 2.0, 5.0, 10.0];
    if let Some(nbd) = NewtonBackwardDifference::new(x_vals_bwd, y_vals_bwd) {
        for x in [0.5, 1.5, 2.5] {
            if let Some(y) = nbd.interpolate(x) {
                println!("✓ f({:.1}) ≈ {:.6}", x, y);
            }
        }
        println!();
    }

    println!("╔══════════════════════════════════════════════════════════════╗");
    println!("║                 All methods executed successfully!           ║");
    println!("╚══════════════════════════════════════════════════════════════╝");
}
