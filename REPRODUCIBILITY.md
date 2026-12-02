# Reproducibility

The pipeline automatically creates two PDF reports:

| PDF | When | Purpose |
|---|---|---|
| `image_versions.pdf` | Docker image build | Software and package versions in the image |
| `env_log.pdf` | Every pipeline run | Image, pipeline version and settings actually used |

For a release, the image PDF should show **3/3 checks passed** and the run PDF **5/5 checks passed**.

---

## New release

Run everything from the `PrePAIReD` folder.

### 1. Choose the image version

If only pipeline code changed and the software environment is unchanged, keep the existing Docker image.

If `Dockerfile`, `environment.yml`, R packages or the base image changes, use a new version, for example:

`0.2.0 → 0.2.1`

A released image version should never be rebuilt with different contents.

---

### 2. Pin the base image

For every new image version:

```bash
docker pull mambaorg/micromamba:latest
docker image inspect --format '{{index .RepoDigests 0}}' mambaorg/micromamba:latest
```

Copy the returned `mambaorg/micromamba@sha256:...` value into the Dockerfile:

```dockerfile
ARG BASE_IMAGE=mambaorg/micromamba@sha256:...
```

This keeps the base image reproducible.

---

### 3. Build and publish the image

Build for Linux/HPC (amd64) and Apple Silicon (arm64) and push it to GitHub. You need a classic GitHub token with `write:packages`:

```bash
echo YOUR_TOKEN | docker login ghcr.io -u YOUR_GITHUB_USERNAME --password-stdin
docker buildx create --use --name multiarch
docker buildx build --platform linux/amd64,linux/arm64 -t ghcr.io/ralser-lab/preprocessing:0.2.1 --push .
```

If `docker buildx create` says the builder already exists, run `docker buildx use multiarch` instead.

Check that it can be downloaded without logging in, and save its report:

```bash
docker logout ghcr.io
docker pull ghcr.io/ralser-lab/preprocessing:0.2.1

mkdir -p image_versions
docker run --rm ghcr.io/ralser-lab/preprocessing:0.2.1 \
  cat /workflow/image_versions.pdf \
  > image_versions/image_versions_preprocessing_0.2.1.pdf
```

Open the PDF and check: **3/3 reproducibility checks passed**, and that the important Python and R package versions look correct.

Set the version in `nextflow.config`:

```groovy
params.container_image = params.container_image ?: 'ghcr.io/ralser-lab/preprocessing:0.2.1'
```

---

### 4. Commit

```bash
git add -A
git commit -m "Release: unified_env_all:0.2.1"
git status
```

Before the final pipeline run, Git should report:

```text
nothing to commit, working tree clean
```

---

### 5. Run the pipeline

Run the pipeline normally, for example:

```bash
cd "/PATH/TO/WORKDIR/"
nextflow run "/PATH/TO/PrePAIReD/nextflow.nf" \
  -profile linux_docker_user \
  --memory '5 GB' \
  --cpus 1
```

The pipeline automatically creates:

```text
env_log.pdf
```

in the working folder before processing starts.

Open it and check:

**5/5 reproducibility checks passed**

Also check that the image shown is `ghcr.io/ralser-lab/preprocessing:0.2.1`.

---

### 6. Publish

Only after steps 3 and 5 passed:

```bash
git push
git tag v0.2.1
git push --tags
```