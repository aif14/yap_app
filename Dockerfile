# Match this tag to the R version in your renv.lock (recommended).
# Example: 4.4.1. If unsure, you can try "latest", but pinning is best.
ARG R_VERSION=4.5.0
FROM rocker/shiny:${R_VERSION}

# Avoid interactive APT prompts during build
ENV DEBIAN_FRONTEND=noninteractive

# ---- System dependencies ----
# Includes your originals (git, libxml2-dev, libmagick++-dev, libssl-dev, libharfbuzz-dev, libfribidi-dev)
# plus build tools + headers needed by ragg/systemfonts/textshaping, etc.
RUN apt-get update && \
    apt-get upgrade -y && \
    apt-get install -y --no-install-recommends \
      cmake \
      build-essential \
      gfortran \
      pkg-config \
      git \
      libcurl4-openssl-dev \
      libxml2-dev \
      libssl-dev \
      zlib1g-dev \
      libbz2-dev \
      libfreetype6-dev \
      libpng-dev \
      libtiff-dev \
      libjpeg-dev \
      libwebp-dev \
      libharfbuzz-dev \
      libfribidi-dev \
      libfontconfig1-dev \
      libmagick++-dev && \
    apt-get clean && rm -rf /var/lib/apt/lists/*

# ---- renv behavior in containers ----
# Disable Posit Package Manager (to avoid your earlier connectivity error),
# keep a small local cache, and use a stable CRAN mirror.
ENV RENV_CONFIG_PPM_ENABLED=FALSE \
    RENV_CONFIG_CACHE_SYMLINKS=FALSE \
    RENV_PATHS_CACHE=/renv/cache

RUN mkdir -p /renv/cache && chown -R root:root /renv

# Pre-install renv globally so restore can bootstrap cleanly
RUN Rscript -e 'options(repos=c(CRAN="https://cloud.r-project.org")); install.packages("renv", quiet=TRUE)'

# Work in Shiny's app directory
WORKDIR /srv/shiny-server

# Copy only lockfile first to maximize Docker layer caching for renv restore
# (If you also have a project "renv/" folder, you can COPY it too, but it's not required.)
COPY renv.lock ./renv.lock

# Restore packages recorded in renv.lock into the project library
# (Bioconductor packages in the lockfile will be handled automatically by renv)
RUN Rscript -e 'renv::restore(prompt = FALSE)'

# Now copy the app sources last (so code changes don’t invalidate the package layer)
# Adjust the left path to your build context.
COPY app/ ./

# Ensure that the expected user is present in the container
RUN if id shiny &>/dev/null && [ "$(id -u shiny)" -ne 999 ]; then \
        userdel -r shiny; \
        id -u 999 &>/dev/null && userdel -r "$(id -un 999)"; \
    fi; \
    useradd -u 999 -m -s /bin/bash shiny; \
    chown -R shiny:shiny /srv/shiny-server/ /var/lib/shiny-server/ /var/log/shiny-server/

# Ensure shiny can read everything we just installed/copied
RUN chown -R shiny:shiny /srv/shiny-server /var/lib/shiny-server /var/log/shiny-server

# Run as the non-root "shiny" user provided by the base image
USER shiny

EXPOSE 3838
CMD ["/usr/bin/shiny-server"]
