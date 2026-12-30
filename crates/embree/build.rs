use std::{env, fs, path};

fn main() {
    println!("cargo:rerun-if-changed=CMakeLists.txt");
    println!("cargo:rerun-if-changed=bridge.cpp");
    println!("cargo:rerun-if-env-changed=HOLDMYDEWAR_EMBREE_ARCHIVE");
    let mut build = cmake::Config::new(".");
    let arm = env::var("CARGO_CFG_TARGET_ARCH").unwrap() == "aarch64";
    build
        .profile("Release")
        .build_target("hmd_bridge")
        .define("HMD_ARM", if arm { "ON" } else { "OFF" });
    if let Some(archive) = env::var_os("HOLDMYDEWAR_EMBREE_ARCHIVE") {
        let file = path::absolute(archive).expect("Embree source archive");
        println!("cargo:rerun-if-changed={}", file.display());
        build.define("EMBREE_ARCHIVE", file);
    } else {
        // Clear a previously configured path in the CMake cache.
        build.define("EMBREE_ARCHIVE", "");
    }
    let prefix = build.build();
    let out = prefix.join("build");
    let notices = prefix.join("licenses/embree");
    fs::create_dir_all(&notices).unwrap();
    for name in ["LICENSE.txt", "third-party-programs.txt"] {
        fs::copy(out.join("e").join(name), notices.join(name)).unwrap();
    }
    println!(
        "cargo:rustc-link-search=native={}",
        out.join("lib").display()
    );
    for lib in fs::read_to_string(out.join("libraries-Release.txt"))
        .unwrap()
        .lines()
    {
        println!("cargo:rustc-link-lib=static={lib}");
    }
    match env::var("CARGO_CFG_TARGET_OS").unwrap().as_str() {
        "macos" => println!("cargo:rustc-link-lib=c++"),
        "windows" => {
            if env::var("CARGO_CFG_TARGET_ENV").unwrap() == "gnu" {
                // Defer the static runtime search to the MinGW linker.
                for lib in ["stdc++", "winpthread"] {
                    println!("cargo:rustc-link-lib=static:-bundle={lib}");
                }
            }
            // Required by Embree's Windows allocator.
            println!("cargo:rustc-link-lib=advapi32");
        }
        _ => println!("cargo:rustc-link-lib=stdc++"),
    }
}
