/// Gauss Elimination with Partial Pivoting
/// Direct method for solving Ax = b by transforming to upper triangular form

pub fn gauss_elimination(a: &[Vec<f64>], b: &[f64]) -> Option<Vec<f64>> {
    let n = a.len();

    // Validation
    if a.is_empty() || b.len() != n {
        println!("Error: Invalid matrix dimensions");
        return None;
    }

    // Check all rows have same length
    for row in a {
        if row.len() != n {
            println!("Error: Matrix is not square");
            return None;
        }
    }

    // Create augmented matrix [A | b]
    let mut matrix = Vec::new();
    for i in 0..n {
        let mut row = a[i].clone();
        row.push(b[i]);
        matrix.push(row);
    }

    // Forward elimination with partial pivoting
    for i in 0..n {
        // Find pivot
        let mut max_row = i;
        for k in (i + 1)..n {
            if matrix[k][i].abs() > matrix[max_row][i].abs() {
                max_row = k;
            }
        }

        // Swap rows
        matrix.swap(i, max_row);

        if matrix[i][i].abs() < 1e-10 {
            println!("Error: Matrix is singular");
            return None;
        }

        // Eliminate column below pivot
        for k in (i + 1)..n {
            let factor = matrix[k][i] / matrix[i][i];
            for j in i..=n {
                matrix[k][j] -= factor * matrix[i][j];
            }
        }
    }

    // Back substitution
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        x[i] = matrix[i][n];
        for j in (i + 1)..n {
            x[i] -= matrix[i][j] * x[j];
        }
        x[i] /= matrix[i][i];
    }

    Some(x)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_gauss_elimination() {
        // System: 4x + y = 1, x + 3y = 2
        let a = vec![vec![4.0, 1.0], vec![1.0, 3.0]];
        let b = vec![1.0, 2.0];

        let solution = gauss_elimination(&a, &b).unwrap();
        assert!(solution.len() == 2);
        // Check if x ≈ 0.1 and y ≈ 0.6
        assert!((solution[0] * 4.0 + solution[1] - 1.0).abs() < 1e-6);
    }
}
