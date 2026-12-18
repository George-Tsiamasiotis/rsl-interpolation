//! Benchmark of separate vs packed 1D interpolations.

use criterion::{BenchmarkId, Criterion, criterion_group, criterion_main};
use ndarray::Array1;
use rsl_interpolation::*;

const XLIN: (f64, f64, usize) = (0.0, 1000.0, 1000);
const X: f64 = 500.0;

// ===============================================================================================

pub fn interp_evals(c: &mut Criterion) {
    let mut acc = Accelerator::new();
    let xarray = Array1::linspace(XLIN.0, XLIN.1, XLIN.2);
    let yarray = xarray.powi(2);

    let xa = xarray.to_vec();
    let ya = yarray.to_vec();

    let linear = LinearInterpolator::build(&xa, &ya).unwrap();
    let cubic = CubicInterpolator::build(&xa, &ya).unwrap();
    let akima = AkimaInterpolator::build(&xa, &ya).unwrap();
    let steffen = SteffenInterpolator::build(&xa, &ya).unwrap();

    let mut group = c.benchmark_group("Packed Evaluations");

    bench_interp(&xa, &ya, &mut acc, &linear, &mut group, "Linear");
    bench_interp(&xa, &ya, &mut acc, &cubic, &mut group, "Cubic");
    bench_interp(&xa, &ya, &mut acc, &akima, &mut group, "Akima");
    bench_interp(&xa, &ya, &mut acc, &steffen, &mut group, "Steffen");

    group.finish();
}

fn bench_interp(
    xa: &Vec<f64>,
    ya: &Vec<f64>,
    acc: &mut Accelerator,
    interp: &dyn Interpolation,
    group: &mut criterion::BenchmarkGroup<'_, criterion::measurement::WallTime>,
    name: &str,
) {
    group.bench_with_input(
        BenchmarkId::new(format!("{name} eval() + eval_deriv()"), X),
        &X,
        |b, &s| {
            b.iter(|| {
                interp
                    .eval(xa, ya, s, acc)
                    .and_then(|_| interp.eval_deriv(xa, ya, s, acc))
                    .unwrap()
            });
        },
    );
    group.bench_with_input(
        BenchmarkId::new(format!("{name} eval_packed()"), X),
        &X,
        |b, &s| {
            b.iter(|| {
                interp.eval_packed(xa, ya, s, acc).unwrap();
            });
        },
    );

    group.bench_with_input(
        BenchmarkId::new(format!("{name} eval() + eval_deriv() + eval_deriv2()"), X),
        &X,
        |b, &s| {
            b.iter(|| {
                interp
                    .eval(xa, ya, s, acc)
                    .and_then(|_| {
                        interp
                            .eval_deriv(xa, ya, s, acc)
                            .and_then(|_| interp.eval_deriv2(xa, ya, s, acc))
                    })
                    .unwrap()
            });
        },
    );
    group.bench_with_input(
        BenchmarkId::new(format!("{name} eval_packed2()"), X),
        &X,
        |b, &s| {
            b.iter(|| {
                interp.eval_packed2(xa, ya, s, acc).unwrap();
            });
        },
    );
}

criterion_group!(benches, interp_evals);
criterion_main!(benches);
