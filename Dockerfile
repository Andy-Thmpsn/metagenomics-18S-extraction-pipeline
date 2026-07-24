FROM ubuntu:24.04

# Avoid interactive prompts during installation
ENV DEBIAN_FRONTEND=noninteractive

# Install dependencies
RUN apt-get update && apt-get install -y \
    bash \
    wget \
    curl \
    git \
    python3 \
    python3-pip \
    && rm -rf /var/lib/apt/lists/*

# Copy project into image
COPY . /app

WORKDIR /app

# Make scripts executable
RUN chmod +x main.sh
RUN find scripts -name "*.sh" -exec chmod +x {} \;

ENTRYPOINT ["./main.sh"]

