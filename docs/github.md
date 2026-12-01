# Put RotorField on GitHub privately

The local working folder is named `magnav`; the GitHub repository is named `rotorfield`, separate from the earlier theoretical MagNav project. The local repository is initialized on `main`, and GitHub CLI (`gh`) is installed on this machine. The first-upload commands below apply before the initial commit and remote are created.

## First upload

Open a terminal in the project:

```sh
cd /Users/mehulbandhu/Documents/ChatGPT/magnav
```

Sign in to the GitHub account that should own the repository. The browser step authenticates GitHub CLI:

```sh
gh auth login --hostname github.com --git-protocol https --web
```

Review the upload selection, then create the initial commit:

```sh
git add --dry-run .
git add .
git diff --cached --stat
git commit -m "Add RotorField simulations, calibration, and flight studies"
```

The ignore rules leave raw recordings, survey snapshots, arrays, and bulk exports local. Selected maps, figures, animations, and summary tables under `docs/` are included. The initial commit is an import of existing work; it does not pretend to be the historical development sequence.

Create a private repository in the signed-in account and push that commit:

```sh
gh repo create rotorfield --private --source=. --remote=origin --push
gh repo view --json nameWithOwner,isPrivate,url
```

Check that `isPrivate` is `true`. The explicit `--private` option chooses the visibility. `--source=.` uses the existing local repository, `--remote=origin` connects it, and `--push` uploads the commit. If `rotorfield` already exists in that account, inspect it before connecting rather than overwriting an existing project.

Official references: [adding local code](https://docs.github.com/en/migrations/importing-source-code/using-the-command-line-to-import-source-code/adding-locally-hosted-code-to-github), [GitHub CLI repository creation](https://cli.github.com/manual/gh_repo_create).

## Later updates

After a new experiment or documentation change:

```sh
git status
git add .
git diff --cached --stat
git commit -m "Describe the actual experiment or change"
git push
```

Write commit messages about the change: for example, “Document Flight 43 setup and add mounting photos.” Keep the experiment's question, setup changes, and outcome together in the [journey](journey.md).

## Maps, photographs, and animation

Store selected still images in `docs/figures/` and short GIF previews or MP4 files in `docs/media/`. The selected media paths are allowed by `.gitignore`; raw recordings and bulk exports remain excluded. A preview can link to the full video:

```markdown
[![Simulation replay](media/navigation-preview.gif)](media/navigation.mp4)
```

Those paths are relative to a Markdown file under `docs/`; the root README uses `docs/media/` instead. Add the source, run identifier, processing, and interpretation to the media notes, and record hashes in the evidence manifest. Use ordinary Git for these small selected assets; a raw-data archive is a separate decision.

Keep repo-relative media links so the selected files stay with the repository and its access controls. Private repository access is separate from a public GitHub Pages site; no site publication is needed for this README. The GSI figures are derived from third-party survey data and do not grant redistribution rights to the underlying survey.

The later decision to make the repository public belongs in [repository settings](https://docs.github.com/en/repositories/managing-your-repositorys-settings-and-features/managing-repository-settings/setting-repository-visibility). Private preparation does not require changing that setting.
