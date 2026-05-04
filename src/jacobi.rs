/// Jacobi Method for solving systems of linear equations Ax = b
/// Iterative method that works well for diagonally dominant matrices

use std::f64;

pub fn jacobi(
    a: &[Vec<f64>],
    b: &[f64],
    initial_guess: &[f64],
    tolerance: f64,
    max_iterations: usize,
) -> Option<Vec<f64>> {
    let n = a.len();

    // Validation
    if a.is_empty() || b.len() != n || initial_guess.len() != n {
        println!("Error: Invalid matrix dimensions");
        return None;
    }

    // Check for diagonal dominance (sufficient but not necessary)
    for i in 0..n {
        let mut sum = 0.0;
        for j in 0..n {
            if i != j {
                sum += a[i][j].abs();
            }
        }
        if a[i][i].abs() <= sum {
            println!("Warning: Matrix may not converge (not strictly diagonally dominant)");
        }
    }

    let mut x = initial_guess.to_vec();
    let mut x_new = vec![0.0; n];

    for _iteration in 0..max_iterations {
        for i in 0..n {
            let mut sum = 0.0;

            for j in 0..n {
                if i != j {
                    sum += a[i][j] * x[j];
                }
            }

            if a[i][i].abs() < 1e-10 {
                println!("Error: Zero diagonal element");
                return None;
            }

            x_new[i] = (b[i] - sum) / a[i][i];
        }

        // Check for convergence
        let mut error = 0.0;
        for i in 0..n {
            error += (x_new[i] - x[i]).abs();
        }

        if error < tolerance {
            return Some(x_new);
        }

        x = x_new.clone();
    }

    println!("Max iterations reached");
    Some(x)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_jacobi() {
        // System: 4x + y = 1, x + 3y = 2
        let a = vec![vec![4.0, 1.0], vec![1.0, 3.0]];
        let b = vec![1.0, 2.0];
        let initial_guess = vec![0.0, 0.0];

        let solution = jacobi(&a, &b, &initial_guess, 1e-6, 100).unwrap();
        assert!(solution.len() == 2);
    }
}
