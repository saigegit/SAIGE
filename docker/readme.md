# Docker image

`wzhou88/saige:<version>` (and `latest`, the newest non-pre-release) is built from `docker/Dockerfile`
for linux/amd64. The scripts `step1_fitNULLGLMM.R`, `step2_SPAtests.R`, `step3_LDmat.R` and
`createSparseGRM.R` are in `/usr/local/bin`, and the repository is in `/app`.

## Automatic build (GitHub Actions)

`.github/workflows/docker.yml` builds the image, checks the installed SAIGE version, runs the command-line
scripts' `--help`, runs the whole numerical test suite inside the image, and pushes it:

* **Publishing a GitHub release** (tag `vX.Y.Z`, which must match `Version:` in `DESCRIPTION`) pushes
  `wzhou88/saige:X.Y.Z` and, unless the release is marked as a pre-release, `wzhou88/saige:latest`.
* **Run workflow** (manual) builds and tests; it pushes `X.Y.Z` (never `latest`) only if "Push" is ticked.
* **Pull requests** that change `docker/`, `pixi.toml` or the workflow build and test only; nothing is pushed.

Pushing needs two repository secrets: `DOCKERHUB_USERNAME` and `DOCKERHUB_TOKEN` (a Docker Hub access token
with write access to `wzhou88/saige`).

## Building by hand

From the repository root (add `--platform linux/amd64` on an ARM machine, where it runs under emulation and is slow):

```
V=$(sed -n 's/^Version: *//p' DESCRIPTION)
docker build -f docker/Dockerfile -t wzhou88/saige:$V .
docker push wzhou88/saige:$V
# for a normal release only:
docker tag wzhou88/saige:$V wzhou88/saige:latest && docker push wzhou88/saige:latest
```

Build from a clean checkout (for example `git archive HEAD | tar -x -C /some/dir`), because the Dockerfile copies
the whole directory into the image.

To run the tests in a built image, copy the scripts back first (the tests expect them in `extdata/`) and install
`tabix`: see the last step of the workflow.
