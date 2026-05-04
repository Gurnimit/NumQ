/// Regula Falsi (False Position) Method
/// Similar to bisection but uses linear interpolation to find the next approximation
/// Often faster convergence than bisection method

pub fn regula_falsi<F>(
    f: F,
    mut a: f64,
    mut b: f64,
    tolerance: f64,
    max_iterations: usize,
) -> Option<f64>
where
    F: Fn(f64) -> f64,
{
    // Check if there's a sign change
    let fa = f(a);
    let fb = f(b);

    if fa * fb >= 0.0 {
        println!("Error: f(a) and f(b) must have opposite signs");
        return None;
    }

    let mut iterations = 0;

    while (b - a).abs() > tolerance && iterations < max_iterations {
        let fa = f(a);
        let fb = f(b);

        // Linear interpolation to find c
        let c = a - (fa * (b - a)) / (fb - fa);
        let fc = f(c);

        if (fc).abs() < tolerance {
            return Some(c);
        }

        if fa * fc < 0.0 {
            b = c;
        } else {
            a = c;
        }

        iterations += 1;
    }

    let fa = f(a);
    let fb = f(b);
    Some(a - (fa * (b - a)) / (fb - fa))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_regula_falsi() {
        let f = |x: f64| x * x - 4.0; // f(x) = x^2 - 4, root at x = 2
        let root = regula_falsi(f, 1.0, 3.0, 1e-6, 100).unwrap();
        assert!((root - 2.0).abs() < 1e-4);
    }
}
