//! Golden tests: every subcommand's stdout and output files, checked against `tests/expected/`.
//! `UPDATE_EXPECTED=1 cargo test --test output` rewrites the goldens.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

const BIN: &str = env!("CARGO_BIN_EXE_cosmochlore");

/// Output files whose contents hang on the csom optimiser (rotations, coordinates), which libm
/// differences between platforms can move in the last digit: only their names are checked.
const NAME_ONLY: [&str; 4] = [
    "_csom_table.csv",
    "_details.csv",
    "_operated.xyz",
    "_merged.mol2",
];

fn tests_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests")
}

/// Runs `args` in a fresh directory holding copies of `fixtures`; returns stdout (version and
/// timing lines dropped) and the files the run wrote, sorted by name.
fn run(dir_name: &str, fixtures: &[&str], args: &[&str]) -> (String, Vec<(String, String)>) {
    let dir = std::env::temp_dir().join(dir_name);
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let mut inputs = Vec::new();
    for fixture in fixtures {
        let name = Path::new(fixture).file_name().unwrap().to_owned();
        fs::copy(tests_dir().join(fixture), dir.join(&name)).unwrap();
        inputs.push(name);
    }

    let out = Command::new(BIN)
        .args(args)
        .current_dir(&dir)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout: String = String::from_utf8(out.stdout)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with("Version:") && !l.starts_with("Program finished in"))
        .map(|l| format!("{l}\n"))
        .collect();

    let mut files: Vec<(String, String)> = fs::read_dir(&dir)
        .unwrap()
        .map(|e| e.unwrap())
        .filter(|e| !inputs.contains(&e.file_name()))
        .map(|e| {
            let name = e.file_name().into_string().unwrap();
            (name, fs::read_to_string(e.path()).unwrap())
        })
        .collect();
    files.sort();
    fs::remove_dir_all(&dir).unwrap();
    (stdout, files)
}

fn name_only(file: &str) -> bool {
    NAME_ONLY.iter().any(|suffix| file.ends_with(suffix))
}

fn read_expected(path: &Path) -> String {
    fs::read_to_string(path)
        .unwrap_or_else(|_| panic!("missing {}", path.display()))
        .replace("\r\n", "\n")
}

/// Checks one case against `tests/expected/<case>/`: `stdout.txt`, `files.txt` (the names of
/// the files written) and the contents of every file not in [`NAME_ONLY`]. With `-s`, stdout
/// must be empty and the same files must be written.
fn check(case: &str, fixtures: &[&str], args: &[&str]) {
    let (stdout, files) = run(&format!("cosmochlore_output_{case}"), fixtures, args);
    let names: String = files.iter().map(|(n, _)| format!("{n}\n")).collect();
    let expected = tests_dir().join("expected").join(case);

    if std::env::var_os("UPDATE_EXPECTED").is_some() {
        let _ = fs::remove_dir_all(&expected);
        fs::create_dir_all(&expected).unwrap();
        fs::write(expected.join("stdout.txt"), &stdout).unwrap();
        fs::write(expected.join("files.txt"), &names).unwrap();
        for (name, contents) in files.iter().filter(|(n, _)| !name_only(n)) {
            fs::write(expected.join(name), contents).unwrap();
        }
    } else {
        assert_eq!(
            stdout,
            read_expected(&expected.join("stdout.txt")),
            "{case}: stdout"
        );
        assert_eq!(
            names,
            read_expected(&expected.join("files.txt")),
            "{case}: files"
        );
        for (name, contents) in files.iter().filter(|(n, _)| !name_only(n)) {
            assert_eq!(
                *contents,
                read_expected(&expected.join(name)),
                "{case}: {name}"
            );
        }
    }

    let silent_args: Vec<&str> = std::iter::once("-s").chain(args.iter().copied()).collect();
    let (silent_stdout, silent_files) = run(
        &format!("cosmochlore_output_{case}_silent"),
        fixtures,
        &silent_args,
    );
    assert_eq!(silent_stdout, "", "{case}: stdout under -s");
    assert_eq!(silent_files, files, "{case}: files under -s");
}

/// Built-in and user shapes with every output file, then a structure without a centre.
#[test]
fn cshm() {
    check(
        "cshm_fehs",
        &["FeHS.xyz", "ebcT-6.yaml"],
        &["cshm", "FeHS.xyz", "-r", "ebcT-6.yaml", "-t", "-i"],
    );
    check(
        "cshm_ml4_nc",
        &["ML4.xyz"],
        &["cshm", "ML4.xyz", "-n", "-t"],
    );
}

#[test]
fn csom() {
    check(
        "csom_fehs",
        &["FeHS.xyz"],
        &[
            "csom",
            "FeHS.xyz",
            "-p",
            "Oh",
            "D4h",
            "-t",
            "--details",
            "--operated",
        ],
    );
}

/// `--full` writes the odis table without `-t`, plus the cshm and csom tables.
#[test]
fn odis() {
    check(
        "odis_fehs_full",
        &["FeHS.xyz"],
        &["odis", "FeHS.xyz", "--full"],
    );
}

/// The warranty part of the licence.
#[test]
fn license() {
    check("license_w", &[], &["license", "w"]);
}

/// One run per coordination number, since each prints its own table.
#[test]
fn gidx() {
    check("gidx_cn4", &["ML4.xyz"], &["gidx", "ML4.xyz", "-t"]);
    check("gidx_cn5", &["ML5.xyz"], &["gidx", "ML5.xyz", "-t"]);
    check("gidx_cn6", &["FeCl6.xyz"], &["gidx", "FeCl6.xyz", "-t"]);
    check(
        "gidx_cn8",
        &["tau8/WF4_PH3_4_D2d.xyz"],
        &["gidx", "WF4_PH3_4_D2d.xyz", "-t"],
    );
}
