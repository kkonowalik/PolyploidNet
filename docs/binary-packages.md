# Ready-made packages (no compiler needed)

Since version 0.3.0 PolyploidNet contains C++ code, so installing it from
GitHub needs a compiler. There are two ways to spare users that. Both need a
step that only the owner of the repository can take.

## 1. Files attached to a release

`.github/workflows/binaries.yaml` builds packages for Windows and macOS (Apple
and Intel processors), each for the current and the previous version of R,
installs every file as a user would, runs the published example with it, and
attaches the files to the release.

To start it: on GitHub, *Releases* > *Draft a new release*, choose a new tag
such as `v0.4.0`, and publish. The files appear about ten minutes later, with
labels such as "Windows, for R 4.5". Users download the file that fits their
version of R and computer, keep its name (on Windows, R reads the name of the
package from it), and install it with

```r
install.packages("ape")
install.packages(file.choose(), repos = NULL)
```

## 2. R-universe

[R-universe](https://r-universe.dev) is a free service of rOpenSci. It checks the
repository every hour, builds packages for Windows, macOS and Linux, and
updates them by itself. Users then need one command and get updates like those
from CRAN:

```r
install.packages("PolyploidNet",
                 repos = c("https://kkonowalik.r-universe.dev", "https://cloud.r-project.org"))
```

This is the better long-term solution. To set it up once
([manual](https://docs.r-universe.dev/publish/set-up.html)):

1. Create a public repository `kkonowalik.r-universe.dev` on GitHub with one
   file, `packages.json`:

   ```json
   [
     {"package": "PolyploidNet", "url": "https://github.com/kkonowalik/PolyploidNet"}
   ]
   ```

   (With `"branch": "*release"` in the entry it offers only published releases
   instead of the current state of `main`.)
2. Install the [R-universe app](https://github.com/apps/r-universe/installations/new)
   on the account. It may only set the check marks of commits.
3. The packages appear within about an hour at <https://kkonowalik.r-universe.dev>.
   Then the command above can replace the first one in the README.
