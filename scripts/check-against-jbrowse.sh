#!/bin/sh
# The one command jbrowse-components' downstream canary runs: rebuild the
# engine from a jbrowse-components checkout
# ($JBROWSE_COMPONENTS, default ../jbrowse-components, already `pnpm
# install`ed), install the package with it, and run the tests on it.
set -eu
here=$(cd "$(dirname "$0")/.." && pwd)
cd "$here"
scripts/build-js.sh
lib=$(mktemp -d)
R CMD INSTALL -l "$lib" .
R_LIBS="$lib" Rscript -e 'testthat::test_dir("tests/testthat",
  package = "ggjbrowse", load_package = "installed", stop_on_failure = TRUE,
  stop_on_warning = TRUE)'
# The R tutorials draw with track settings from the website tutorials. This
# fails when one is gone from this checkout's pages, and only warns when a page
# has changed since the R tutorial was last compared with it.
JBROWSE_COMPONENTS=${JBROWSE_COMPONENTS:-../jbrowse-components} \
  TUTORIALS_REF=HEAD Rscript scripts/tutorials.R --lint
