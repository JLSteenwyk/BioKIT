# Bioconda Release Automation

The `Sync Bioconda release` workflow opens a Bioconda recipe PR for
`jlsteenwyk-biokit` after a stable GitHub release is published. It does not
publish to PyPI, merge upstream PRs, or upload Conda packages. Bioconda controls
review and publication.

## One-Time Setup

1. Keep a fork of `bioconda/bioconda-recipes`. The default is
   `JLSteenwyk/bioconda-recipes`; override it with repository variable
   `BIOCONDA_FORK=OWNER/bioconda-recipes` if needed.
2. Add repository Actions secret `BIOCONDA_GITHUB_TOKEN` in GitHub's settings
   or with `gh secret set BIOCONDA_GITHUB_TOKEN --repo JLSteenwyk/BioKIT`.
   Enter the credential interactively; never put it in a file or command-line
   argument. It must be able to push branches to the fork and open PRs in the
   upstream repository, for example a classic PAT with `public_repo` scope and
   an expiry. The built-in `GITHUB_TOKEN` cannot substitute for it.
3. Run a dry run for an existing PyPI release before relying on publication.

## Release and Rerun

Publish the package to PyPI, then publish the stable GitHub release with tag
`X.Y.Z` or `vX.Y.Z`. The workflow waits up to about 15 minutes for both PyPI
artifacts. Drafts do not trigger it and prereleases are skipped.

To run it by hand, open **Sync Bioconda release** under Actions and choose
**Run workflow** with the published version. `dry_run` defaults to `true`: the
recipe is built and tested, but nothing is pushed. Rerun with `dry_run=false`
to open the PR.

```sh
gh workflow run bioconda-release.yml --repo JLSteenwyk/BioKIT \
  --ref main -f version=1.3.1 -f dry_run=true
```

If a release is created with the built-in `GITHUB_TOKEN`, its release event
does not start other workflows; dispatch this workflow by hand instead.

Until Bioconda merges the initial recipe, the workflow links to the existing
recipe PR in its run summary. Update that PR from the published artifacts
using the local sync command below. After the initial merge, normal updates
are built and submitted automatically.

## What Gets Synchronized

- The release's wheel and source archive are downloaded from PyPI and checked
  against the SHA256 digests PyPI reports.
- Wheel metadata supplies the version, console scripts, Python constraint, and
  runtime requirements. Nothing is imported from the checkout.
- Dependency names use the explicit `DEPENDENCIES` mapping in `sync.py`, for
  example PyPI `matplotlib` to Conda `matplotlib-base`. Unknown names, markers,
  extras, URLs, and unsupported constraints fail for manual review. `cython`,
  listed through 1.3.1 but never imported, is dropped.
- Other recipe fields are kept. `--help` checks are added for new entry points
  and removed for deleted ones. `run_test.py`, copied from `package_test.py`,
  checks every installed command, imports, GC content, and headless plotting.
  conda-build runs it automatically.
- A new version starts at build 0; other changes to the current version
  increment the build number. A synchronized recipe is left unchanged.

## Publishing and Failures

The build job has no write credential. A separate publish job receives only
the generated recipe and uses the secret for GitHub operations. Actions are
pinned to commit SHAs.

Publishing uses branch `biokit-release/X.Y.Z` in the fork, normal commits, and
non-force pushes; reruns update the same PR. If another open PR touches
`recipes/jlsteenwyk-biokit`, such as a Bioconda autobump PR, the run fails with
its URL instead of opening a duplicate. If the upstream recipe changed during
the build, publication stops and asks for a rerun. Generated recipes are kept
as the `bioconda-recipe` artifact for 14 days, including after a failed build.

## Local Verification

```sh
python -m pip install -r scripts/bioconda/requirements.txt
python -m pytest tests/unit/test_bioconda_release.py
python scripts/bioconda/sync.py --version 1.3.1 \
  --recipe /path/to/bioconda-recipes/recipes/jlsteenwyk-biokit --output /tmp/sync-result.json
```

The sync command edits the supplied recipe, so use a separate checkout. A
second run against unchanged inputs reports `"changed": false`. The tests mock
PyPI and GitHub and never push.
