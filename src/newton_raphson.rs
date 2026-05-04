/// Newton-Raphson Method
/// Uses derivative information to find roots faster than bisection methods
/// Requires both function f and its derivative f'

pub fn newton_raphson<F, DF>(
    f: F,
    df: DF,
    mut x: f64,
    tolerance: f64,
    max_iterations: usize,
) -> Option<f64>
where
    F: Fn(f64) -> f64,
    DF: Fn(f64) -> f64,
{
    let mut iterations = 0;

    while iterations < max_iterations {
        let fx = f(x);
        let dfx = df(x);

        if (dfx).abs() < 1e-10 {
            println!("Error: Derivative is too close to zero");
            return None;
        }

        let x_new = x - fx / dfx;

        if (x_new - x).abs() < tolerance {
            return Some(x_new);
        }

        x = x_new;
        iterations += 1;
    }

    Some(x)
}

/// Newton-Raphson with automatic differentiation approximation
/// Uses finite differences to approximate the derivative if not available
pub fn newton_raphson_approx<F>(
    f: F,
    mut x: f64,
    tolerance: f64,
    max_iterations: usize,
) -> Option<f64>
where
    F: Fn(f64) -> f64,
{
    let h = 1e-7;
    let mut iterations = 0;

    while iterations < max_iterations {
        let fx = f(x);
        let dfx = (f(x + h) - f(x - h)) / (2.0 * h);

        if (dfx).abs() < 1e-10 {
            println!("Error: Derivative is too close to zero");
            return None;
        }

        let x_new = x - fx / dfx;

        if (x_new - x).abs() < tolerance {
            return Some(x_new);
        }

        x = x_new;
        iterations += 1;
    }

    Some(x)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_newton_raphson() {
        let f = |x: f64| x * x - 4.0; // f(x) = x^2 - 4
        let df = |x: f64| 2.0 * x; // f'(x) = 2x
        let root = newton_raphson(f, df, 1.0, 1e-6, 100).unwrap();
        assert!((root - 2.0).abs() < 1e-4);
    }

    #[test]
    fn test_newton_raphson_approx() {
        let f = |x: f64| x * x - 4.0;
        let root = newton_raphson_approx(f, 1.0, 1e-6, 100).unwrap();
        assert!((root - 2.0).abs() < 1e-3);
    }
}
