/// Gauss-Seidel Method for solving systems of linear equations Ax = b
/// Improved version of Jacobi method - uses updated values immediately

pub fn gauss_seidel(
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

    let mut x = initial_guess.to_vec();

    for _iteration in 0..max_iterations {
        let x_old = x.clone();

        for i in 0..n {
            let mut sum_before = 0.0;
            let mut sum_after = 0.0;

            for j in 0..i {
                sum_before += a[i][j] * x[j];
            }

            for j in (i + 1)..n {
                sum_after += a[i][j] * x_old[j];
            }

            if a[i][i].abs() < 1e-10 {
                println!("Error: Zero diagonal element");
                return None;
            }

            x[i] = (b[i] - sum_before - sum_after) / a[i][i];
        }

        // Check for convergence
        let mut error = 0.0;
        for i in 0..n {
            error += (x[i] - x_old[i]).abs();
        }

        if error < tolerance {
            return Some(x);
        }
    }

    println!("Max iterations reached");
    Some(x)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_gauss_seidel() {
        // System: 4x + y = 1, x + 3y = 2
        let a = vec![vec![4.0, 1.0], vec![1.0, 3.0]];
        let b = vec![1.0, 2.0];
        let initial_guess = vec![0.0, 0.0];

        let solution = gauss_seidel(&a, &b, &initial_guess, 1e-6, 100).unwrap();
        assert!(solution.len() == 2);
    }
}
