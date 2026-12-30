# Maintain the checks

The [Checks workflow](../.github/workflows/checks.yml) tests the supported toolchains, numerical results and installation procedures.
The [Release workflow](../.github/workflows/release.yml) uses the same checks before publication.
The [verification guide](../docs/validation.md#run-the-checks) gives the local commands.

## Select a check

| Event | Checks |
|---|---|
| Pull request, merge queue or push to `main` | Workflow syntax, file checks, Rust and Python tests, dependency audits and Linux installation with Python 3.12 |
| Manual run of **Checks** or Monday at 04:23 UTC | The same checks, independent numerical comparisons and release benchmarks |
| Manual run of **Release** | All checks, installation on five platforms and validation of the release files. No publication. |
| Push of a version tag, for example `v0.1.0` | The release checks and publication to PyPI after all required jobs pass |

A new commit cancels the previous check for the same pull request or for `main`.
The reference job records the processor, compiler, thread count and times in the run summary.
Use the same machine for a direct comparison of two revisions.

For a change to a numerical method, run the full checks before you merge the change.
Use `--full` locally or select **Run workflow** in **Checks**.
Use the [reference cases](../docs/validation.md#independent-checks) to identify the physical quantity and its acceptance limit.

## Configure publication

1. Create the `pypi` environment in the GitHub repository `kmnhan/holdmydewar`.
2. Restrict deployments to release tags that match `v*`.
3. Check the [PyPI Trusted Publisher](https://docs.pypi.org/trusted-publishers/creating-a-project-through-oidc/) settings against this table.

| Setting | Value |
|---|---|
| PyPI project | `holdmydewar` |
| GitHub owner | `kmnhan` |
| Repository | `holdmydewar` |
| Workflow file | `release.yml` |
| Environment | `pypi` |

Only the publication job can request an identity token. No PyPI API token is necessary.

## Release a version

1. Set the version in the root [Cargo.toml](../Cargo.toml). Update `Cargo.lock` and `uv.lock` as necessary.
2. Merge the changes and select **Actions → Release → Run workflow** for the release commit.
3. Check the results and the six files in the `release-files` artifact.
4. Create and push a tag with `v` followed by the exact version from `Cargo.toml`.
5. Check the files on the [PyPI project page](https://pypi.org/project/holdmydewar/).

The tag starts a new run. Each platform builds a wheel from the same source archive.
The workflow tests Python 3.12 through 3.15 on Linux and macOS for x86-64 and Arm64, and on Windows for x86-64.
Each installed wheel runs the [command examples](../examples/README.md). The radiation examples use fixed random seeds.
The complete radiation reports must agree exactly across all five platforms.
The comparisons include the offset apertures, pinhole, square plates, spheres, shells, [reflective enclosure](#compare-the-installed-searches) and [coupled reflective shells](../docs/coupled-validation.md#reflections-and-uncertainty).
The publication job uploads the verified source archive and five wheels without rebuilding them.

If a check fails, examine the failed job before you run it again.
A failed test or a tag that differs from the crate version blocks publication.
If radiation results differ, compare the `reports-*` artifacts. Check the ray counts and the source contributions first.

## Build the ray search

The default Cargo feature `embree` links [Embree 4.5.0](https://github.com/RenderKit/embree/releases/tag/v4.5.0) into the solver.
The build uses the CPU kernels and the internal task scheduler.
The wheel includes the license and third-party notices from the same archive in `holdmydewar/licenses/embree/`.
No system installation of Embree or oneTBB is necessary.

1. Install CMake 3.24 or later and a C++ compiler. On Windows, use the Visual Studio C++ build tools.
2. For an offline build, set `HOLDMYDEWAR_EMBREE_ARCHIVE` to the absolute path of the [source archive](https://codeload.github.com/RenderKit/embree/tar.gz/refs/tags/v4.5.0).
3. Run `cargo build --release --locked`.

CMake downloads the archive if you omit the path. Both modes verify the SHA-256 digest in [CMakeLists.txt](../crates/embree/CMakeLists.txt).
For a Rust-only build, run `cargo build --release --locked --no-default-features`.
When you update Embree, check the notices and update their digests in [the package checks](../scripts/check_package.py).
If you distribute the executable separately, include the same notices.

### Select the search method

| `HOLDMYDEWAR_RAY_BACKEND` | Behavior for triangle meshes |
|---|---|
| `auto` or unset | Use Embree if scene construction succeeds. Otherwise, use Rust. |
| `embree` | Require Embree at scene construction. Report an error if it is unavailable. |
| `rust` | Use the Rust search for every ray. |

The scene uses [robust mode](https://github.com/RenderKit/embree/blob/v4.5.0/doc/src/api/rtcSetSceneFlags.md).
Embree searches expanded bounding boxes around the triangles. Rust tests the candidates with the original ray and double-precision vertices.
For a tied hit, a ray outside the precision limits or a traversal error, Rust repeats the complete search.
The search preserves the input face number, surface normal and barycentric coordinates for local heat loads.
Analytical surfaces always use the same Rust equations.

### Compare the installed searches

1. Build the release executable.
2. Run `python scripts/benchmark_rays.py target/release/holdmydewar`. On Windows, append `.exe` to the path.
3. Check that the complete reports agree before you compare the times.

The benchmark uses a reflective enclosure with 12288 triangles and 32768 ray histories.
It alternates the search order and reports the median of five runs after one warm-up per method.
Each time includes process startup, model input, scene construction, ray tracing and report output.
The package check runs the same comparison with four workers on each platform.

## Rust version support

The `rust-version` field in [Cargo.toml](../Cargo.toml) specifies the minimum supported Rust version (MSRV) for source builds.
The [toolchain file](../rust-toolchain.toml) selects the compiler for development, wheel builds and reference calculations.
Continuous integration tests the minimum version and the latest stable release.

Before you change the toolchain, compare the [release benchmarks](../docs/validation.md#performance) with both compilers on the same machine.
Use the same lock file and worker count for both builds.
Raise the minimum when a dependency or a language feature requires a newer compiler.
Update the manifest, the test matrix and the [setup instructions](../docs/validation.md#set-up-the-development-environment) together.
Identify the new minimum and the reason for the change in the release notes.

See [Cargo guidance on support periods](https://doc.rust-lang.org/cargo/reference/rust-version.html#selecting-supported-rust-versions).

## Review a Rust change

1. Check public names, units, examples and error conditions against the [Rust API Guidelines](https://rust-lang.github.io/api-guidelines/checklist.html).
2. Add a test that reproduces each incorrect result.
3. For a change to a calculation, compare the result with an analytical or independent reference.
4. Run the [standard checks](../docs/validation.md#run-the-checks) with the minimum and stable Rust versions.
5. For a performance change, run the [benchmark](../docs/validation.md#performance) on both revisions under the same conditions.
6. Compare the results and errors before you compare the times.

## Change a dependency

1. Check the minimum supported Rust version in [Cargo.toml](../Cargo.toml).
2. Update the applicable manifest and lock file together.
3. Examine the dependency changes with `cargo tree --locked` or `uv tree --locked`.
4. Run `cargo audit --file Cargo.lock` with [cargo-audit](https://github.com/RustSec/rustsec/tree/main/cargo-audit).
5. Run [`uv audit --locked`](https://docs.astral.sh/uv/reference/cli/#uv-audit).
6. Review maintenance warnings and security advisories separately.
7. Test the minimum and stable Rust versions.

Cargo uses the [Rust version](https://doc.rust-lang.org/cargo/reference/rust-version.html) in the manifest when it selects compatible dependencies.
If an update requires a newer compiler, review the support policy before you change that version.

## Change the workflow

1. Verify the release tag in the source repository of each action.
2. Use the full commit ID in `uses`.
3. Put the release version in the adjacent comment.
4. Keep repository permissions at the [minimum required level](https://docs.github.com/en/actions/reference/security/secure-use).
5. Run `actionlint` from the repository root.
6. Run the affected checks with the commands in the verification guide.

Keep the [merge queue event](https://docs.github.com/en/actions/reference/workflows-and-actions/events-that-trigger-workflows#merge_group) when you change the triggers.
GitHub requests checks for the combined changes before it updates the branch.
