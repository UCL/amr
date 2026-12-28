use std::path::{Path, PathBuf};
use std::process::Command;

fn git_checkout_output(root: &Path, args: &[&str]) -> String {
    let mut git = Command::new("git");
    for (key, _) in std::env::vars_os() {
        if key
            .to_string_lossy()
            .to_ascii_uppercase()
            .starts_with("GIT_")
        {
            git.env_remove(key);
        }
    }
    let output = git
        .current_dir(root)
        .env("GIT_NO_REPLACE_OBJECTS", "1")
        .env("GIT_OPTIONAL_LOCKS", "0")
        .args([
            "-c",
            "core.fsmonitor=false",
            "-c",
            "core.untrackedCache=false",
        ])
        .args(args)
        .output()
        .unwrap_or_else(|error| panic!("native provenance requires local Git: {error}"));
    assert!(
        output.status.success(),
        "native provenance cannot verify source with git {}: {}",
        args.join(" "),
        String::from_utf8_lossy(&output.stderr).trim_end(),
    );
    String::from_utf8(output.stdout).expect("native provenance Git metadata must be UTF-8")
}

fn verified_source_commit(requested: &str) -> String {
    let root = PathBuf::from(
        std::env::var_os("CARGO_MANIFEST_DIR").expect("Cargo must identify the source root"),
    )
    .canonicalize()
    .expect("native provenance requires a readable source root");
    let top = git_checkout_output(&root, &["rev-parse", "--show-toplevel"]);
    let top = Path::new(top.trim_end_matches(['\r', '\n']))
        .canonicalize()
        .expect("native provenance requires a readable Git checkout");
    assert_eq!(
        root, top,
        "native provenance source root must be the root of its Git checkout"
    );
    let head = git_checkout_output(&root, &["rev-parse", "--verify", "HEAD^{commit}"]);
    let head = head.trim_end_matches(['\r', '\n']);
    assert_eq!(
        requested, head,
        "AMR_SOURCE_COMMIT differs from the actual checkout HEAD"
    );

    assert!(
        git_checkout_output(
            &root,
            &[
                "status",
                "--porcelain=v1",
                "--untracked-files=all",
                "--ignore-submodules=none"
            ],
        )
        .is_empty(),
        "native provenance requires a clean source checkout"
    );

    // Hash the actual checkout bytes against the committed blobs. This also
    // covers changes a Git index may hide or a checkout filter may normalize.
    let tree = git_checkout_output(&root, &["ls-tree", "-r", "-z", "--full-tree", head]);
    let entries: Vec<_> = tree
        .split_terminator('\0')
        .map(|entry| {
            let (object, path) = entry.split_once('\t').expect("Git tree entry needs a path");
            let blob = object
                .strip_prefix("100644 blob ")
                .or_else(|| object.strip_prefix("100755 blob "))
                .expect("native provenance requires regular tracked source files");
            assert!(
                !path.contains(['\r', '\n']),
                "native provenance cannot track a source pathname containing a line break"
            );
            assert!(
                root.join(path)
                    .symlink_metadata()
                    .is_ok_and(|metadata| metadata.is_file()),
                "native provenance source is missing or is not a regular file: {path}"
            );
            println!("cargo:rerun-if-changed={path}");
            (blob, path)
        })
        .collect();
    assert!(
        !entries.is_empty(),
        "native provenance requires checked out source files"
    );
    for batch in entries.chunks(64) {
        let mut args = vec!["hash-object", "--no-filters", "--"];
        args.extend(batch.iter().map(|(_, path)| *path));
        let actual = git_checkout_output(&root, &args);
        let mut hashes = actual.lines();
        for &(blob, path) in batch {
            assert_eq!(
                hashes.next(),
                Some(blob),
                "native provenance source bytes differ from the committed blob: {path}"
            );
        }
        assert!(hashes.next().is_none(), "unexpected Git source hash output");
    }

    // Cargo must rerun the verification after Git changes even when all tracked
    // file timestamps are preserved or two commits carry the same tree.
    for name in ["HEAD", "index", "refs", "packed-refs"] {
        let git_path = git_checkout_output(&root, &["rev-parse", "--git-path", name]);
        let path = root.join(git_path.trim_end_matches(['\r', '\n']));
        if path.exists() {
            println!("cargo:rerun-if-changed={}", path.display());
        }
    }
    head.to_owned()
}

fn main() {
    println!("cargo:rerun-if-env-changed=AMR_SOURCE_COMMIT");
    if let Some(commit) = std::env::var_os("AMR_SOURCE_COMMIT") {
        let commit = commit
            .to_str()
            .expect("AMR_SOURCE_COMMIT must be valid UTF-8");
        assert!(
            commit.len() == 40
                && commit
                    .bytes()
                    .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte)),
            "AMR_SOURCE_COMMIT must be a full lowercase hexadecimal Git commit"
        );
        let actual_commit = verified_source_commit(commit);
        println!("cargo:rustc-env=AMR_V3_COMPILED_SOURCE_COMMIT={actual_commit}");
    } else {
        // An inherited rustc environment value must not enable provenance.
        println!("cargo:rustc-env=AMR_V3_COMPILED_SOURCE_COMMIT=");
    }

    println!("cargo:rerun-if-changed=src/engine_v3/genotype_reduce_avx512.c");
    println!("cargo:rerun-if-changed=src/engine_v3/genotype_profile_summary_avx512.c");
    println!("cargo:rerun-if-changed=src/engine_v3/acquisition_avx512.c");
    println!("cargo:rerun-if-changed=src/engine_v3/carrier_reconciliation_avx512.c");

    if std::env::var_os("CARGO_FEATURE_NATIVE_C_KERNELS").is_none() {
        return;
    }

    if std::env::var("CARGO_CFG_TARGET_ARCH").as_deref() != Ok("x86_64") {
        return;
    }
    let mut build = cc::Build::new();
    build.opt_level(3);
    build.file("src/engine_v3/genotype_reduce_avx512.c");
    build.file("src/engine_v3/genotype_profile_summary_avx512.c");
    build.file("src/engine_v3/acquisition_avx512.c");
    build.file("src/engine_v3/carrier_reconciliation_avx512.c");
    if std::env::var("TARGET").unwrap_or_default().contains("msvc") {
        // The acquisition ABI checks use C11 _Static_assert.
        build.flag_if_supported("/std:c11");
    } else {
        build.flag_if_supported("-march=native");
        build.flag_if_supported("-fstrict-aliasing");
        build.flag_if_supported("-mavx512f");
        build.flag_if_supported("-mavx512bw");
        build.flag_if_supported("-mavx512dq");
        build.flag_if_supported("-mavx512vl");
        build.flag_if_supported("-mavx512vbmi2");
        build.flag_if_supported("-mavx512vpopcntdq");
    }
    build.compile("amr_engine_v3_native_kernels");
    if std::env::var("CARGO_CFG_TARGET_FAMILY").as_deref() == Ok("unix") {
        println!("cargo:rustc-link-lib=m");
    }
}
