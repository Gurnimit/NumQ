/// Newton Forward Difference Formula
/// Interpolation method for equally spaced data points
/// Uses forward differences to approximate polynomial interpolation

pub struct NewtonForwardDifference {
    x_values: Vec<f64>,
    y_values: Vec<f64>,
    h: f64, // step size
}

impl NewtonForwardDifference {
    pub fn new(x_values: Vec<f64>, y_values: Vec<f64>) -> Option<Self> {
        if x_values.len() != y_values.len() || x_values.len() < 2 {
            println!("Error: Invalid input data");
            return None;
        }

        // Check if points are equally spaced
        let h = x_values[1] - x_values[0];
        for i in 1..x_values.len() - 1 {
            if (x_values[i + 1] - x_values[i] - h).abs() > 1e-10 {
                println!("Warning: Points may not be equally spaced");
            }
        }

        Some(NewtonForwardDifference {
            x_values,
            y_values,
            h,
        })
    }

    /// Compute forward difference table
    fn compute_differences(&self) -> Vec<Vec<f64>> {
        let n = self.y_values.len();
        let mut diff_table = vec![vec![0.0; n]; n];

        // First column is the function values
        for i in 0..n {
            diff_table[i][0] = self.y_values[i];
        }

        // Compute differences
        for j in 1..n {
            for i in 0..(n - j) {
                diff_table[i][j] = diff_table[i + 1][j - 1] - diff_table[i][j - 1];
            }
        }

        diff_table
    }

    /// Interpolate value at point x
    pub fn interpolate(&self, x: f64) -> Option<f64> {
        let n = self.x_values.len();
        let diff_table = self.compute_differences();

        let x0 = self.x_values[0];
        let p = (x - x0) / self.h;

        let mut result = diff_table[0][0];
        let mut factorial = 1.0;
        let mut p_product = p;

        for i in 1..n {
            factorial *= i as f64;
            result += (p_product / factorial as f64) * diff_table[0][i];
            p_product *= p - i as f64;
        }

        Some(result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_newton_forward_difference() {
        let x_values = vec![0.0, 1.0, 2.0, 3.0];
        let y_values = vec![1.0, 2.0, 5.0, 10.0]; // y = x^2 + 1

        let nfd = NewtonForwardDifference::new(x_values, y_values).unwrap();
        let result = nfd.interpolate(1.5).unwrap();
        assert!(result > 0.0);
    }
}
