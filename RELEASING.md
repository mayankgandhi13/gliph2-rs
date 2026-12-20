# Releasing gliph2-rs

Releases are driven by a version tag. Pushing a tag `vX.Y.Z` triggers two
workflows that publish the three artefacts from one commit:

| Artefact            | Registry   | Workflow                       |
| ------------------- | ---------- | ------------------------------ |
| `gliph2-rs` crate   | crates.io  | `.github/workflows/release-crate.yml` |
| `gliph2rs` wheels   | PyPI       | `.github/workflows/wheels.yml` (`publish` job) |
| `gliph2` R package  | GitHub     | installed with `remotes::install_github()`; not published to CRAN |

The R package is installed from source off a tag, so it needs no publish
step — a tag is enough.

## One-time setup

These are done once by the repository owner, before the first release.

### crates.io token

1. On <https://crates.io/settings/tokens>, create a token scoped to publish
   `gliph2-rs` (scope: `publish-update`, crate: `gliph2-rs`).
2. In the repo: **Settings → Secrets and variables → Actions → New repository
   secret**, name `CARGO_REGISTRY_TOKEN`, paste the token.
3. Optional but recommended: create an **Environment** named `crates-io`
   (Settings → Environments) and add required reviewers, so a human approves
   each crates.io publish.

### PyPI trusted publishing (no token)

The wheels workflow uses PyPI Trusted Publishing (OIDC) — there is no PyPI
token to store.

1. On <https://pypi.org/manage/account/publishing/>, add a **pending
   publisher** for the project `gliph2rs`:
   - Owner: `mayankgandhi13`
   - Repository: `gliph2-rs`
   - Workflow name: `wheels.yml`
   - Environment name: `pypi`
2. In the repo, create an **Environment** named `pypi` (Settings →
   Environments). Add required reviewers if you want to approve each PyPI
   publish.

(If you would rather use a token than trusted publishing, create a PyPI API
token, store it as `PYPI_API_TOKEN`, and add `with: password:
${{ secrets.PYPI_API_TOKEN }}` to the `pypa/gh-action-pypi-publish` step.)

## Cutting a release

1. Pick the new version `X.Y.Z` (semver). Update it in **all three** manifests
   so the tag matches every artefact:
   - `Cargo.toml` → `version`
   - `bindings/python/pyproject.toml` → `version` (and
     `bindings/python/Cargo.toml` if it pins one)
   - `bindings/r/DESCRIPTION` → `Version`
2. Update `CHANGELOG.md` (if present) with the notable changes.
3. Run the local pre-flight checks:

   ```bash
   cargo test
   cargo clippy --all-targets -- -D warnings
   cargo fmt --check
   cargo publish --dry-run
   ```

4. Commit the version bump and push to `main`. Wait for CI to go green.
5. Tag and push the tag:

   ```bash
   git tag -a vX.Y.Z -m "gliph2-rs vX.Y.Z"
   git push origin vX.Y.Z
   ```

6. The `release-crate` and `wheels` workflows run. If you set required
   reviewers on the `crates-io` and `pypi` environments, approve the publish
   jobs in the Actions tab.
7. Verify:
   - <https://crates.io/crates/gliph2-rs> shows the new version
   - <https://pypi.org/project/gliph2rs/> shows the new version
   - `pip install gliph2rs==X.Y.Z` and `cargo add gliph2-rs@X.Y.Z` resolve

## If a publish fails

- A crate version can be **yanked** (`cargo yank --version X.Y.Z`) but never
  deleted or overwritten. A broken release means publishing `X.Y.Z+1`.
- PyPI likewise does not allow re-uploading a filename. Bump the version.
- The `release-crate` workflow fails fast if the tag does not match
  `Cargo.toml`'s version, so a mismatched tag is caught before anything is
  uploaded.
