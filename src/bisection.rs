/// Bisection Method
/// Finds the root of a function f(x) = 0 in the interval [a, b]
/// by repeatedly bisecting the interval and selecting the subinterval where the sign change occurs

pub fn bisection<F>(f: F, mut a: f64, mut b: f64, tolerance: f64, max_iterations: usize) -> Option<f64>
where
    F: Fn(f64) -> f64,
{
    // Check if there's a sign change (root exists in the interval)
    if f(a) * f(b) >= 0.0 {
        println!("Error: f(a) and f(b) must have opposite signs");
        return None;
    }

    let mut c: f64;
    let mut iterations = 0;

    while (b - a).abs() > tolerance && iterations < max_iterations {
        c = (a + b) / 2.0;
        let fc = f(c);

        if (fc).abs() < tolerance {
            return Some(c);
        }

        if f(a) * fc < 0.0 {
            b = c;
        } else {
            a = c;
        }

        iterations += 1;
    }

    Some((a + b) / 2.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_bisection() {
        let f = |x: f64| x * x - 4.0; // f(x) = x^2 - 4, root at x = 2
        let root = bisection(f, 1.0, 3.0, 1e-6, 100).unwrap();
        assert!((root - 2.0).abs() < 1e-4);
    }
}
