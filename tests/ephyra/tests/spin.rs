use std::path::Path;
use std::process::Command;

use ephyra::{Gen, any, gens};

#[derive(Debug, Clone, ephyra::Arbitrary)]
struct Case {
    #[ephyra(gen = gens::int(0u8..=3))]
    rank: u8,
    #[ephyra(gen = gens::int(-180i16..=180))]
    degrees: i16,
}

#[ephyra::generator]
fn valid_case(c: &Case) -> bool {
    c.rank <= 3 && (-180..=180).contains(&c.degrees)
}

#[ephyra::generator(valid_case)]
fn cases() -> impl Gen<Value = Case> {
    any::<Case>()
}

#[ephyra::generator]
fn valid_angle(a: &i16) -> bool {
    (0..=100).contains(a)
}

#[ephyra::generator(valid_angle)]
fn mirror_angles() -> impl Gen<Value = i16> {
    gens::int(0i16..=100)
}

fn check_python(property: &str, rank: u8, angle: i16) {
    let here = Path::new(env!("CARGO_MANIFEST_DIR"));
    let python =
        std::env::var_os("PYTHON").unwrap_or_else(|| here.join("../../.venv/bin/python").into());
    let output = Command::new(python)
        .arg(here.join("oracle.py"))
        .args([property, &rank.to_string(), &angle.to_string()])
        .output()
        .expect("could not run the spinspg Python environment");
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

#[ephyra::test(gen = cases(), tests = 32)]
fn rank_is_frame_invariant(case: Case) {
    check_python("rank", case.rank, case.degrees);
}

#[ephyra::test(gen = cases(), tests = 32)]
fn membership_fixes_moments(case: Case) {
    check_python("membership", case.rank, case.degrees);
}

#[ephyra::test(gen = cases(), tests = 32)]
fn procrustes_recovers_an_exact_fit(case: Case) {
    check_python("fit", case.rank, case.degrees);
}

#[ephyra::test(gen = mirror_angles(), tests = 128)]
fn coplanar_mirror_neighborhood(milliradians: i16) {
    check_python("near_mirror", 2, milliradians);
}

#[test]
fn shrinkers_make_progress() {
    use ephyra::{Config, check_shrinker};

    let config = Config::default().tests(512).seed(42).no_regressions();
    check_shrinker(&config, cases(), valid_case, |c| {
        u64::from(c.rank) + u64::from(c.degrees.unsigned_abs())
    })
    .assert_passed();
    check_shrinker(&config, mirror_angles(), valid_angle, |a| {
        u64::from(a.unsigned_abs())
    })
    .assert_passed();
}
