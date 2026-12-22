# The port's side of the replay of Picard's tests: the pinned oracle image, so the same libraries and
# the same paths, with the two R packages that the port's plot scripts load (docs/plots.md). The
# distribution's builds, as the charts-with-r job installs them, so nothing is compiled from CRAN.
FROM picard-rs-oracle:3.5.0
RUN for attempt in 1 2 3; do \
      apt-get update \
      && apt-get install -y --no-install-recommends r-cran-ggplot2 r-cran-cowplot \
      && break; \
      echo "apt attempt $attempt failed; retrying"; sleep 10; \
    done \
 && Rscript -e 'for (p in c("ggplot2", "cowplot")) library(p, character.only=TRUE)' \
 && rm -rf /var/lib/apt/lists/*
