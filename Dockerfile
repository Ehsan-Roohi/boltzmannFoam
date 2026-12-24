# boltzmannFoam with its page for the browser, for a Mac or any other system with Docker:
#   docker build -t boltzmannfoam "https://github.com/Ehsan-Roohi/boltzmannFoam.git#main"
#   docker run --rm -p 127.0.0.1:8765:8765 -v "$HOME/boltzmannRuns:/root/boltzmannRuns" boltzmannfoam
# then open http://localhost:8765
FROM ubuntu:24.04
ENV DEBIAN_FRONTEND=noninteractive
COPY . /opt/boltzmannFoam-package
RUN /opt/boltzmannFoam-package/install.sh --prefix /opt/boltzmannFoam && rm -rf /var/lib/apt/lists/*
ENV PATH=/opt/boltzmannFoam/bin-links:$PATH
EXPOSE 8765
CMD ["boltzmannStudio", "--no-browser", "--listen", "0.0.0.0"]
