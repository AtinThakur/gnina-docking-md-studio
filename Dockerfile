FROM python:3.12-slim

ENV DEBIAN_FRONTEND=noninteractive
ENV PYTHONDONTWRITEBYTECODE=1
ENV PYTHONUNBUFFERED=1

# Core runtime libraries, OpenBabel, and AutoDock Vina v1.2.7 (CPU-fast for Cloud Run)
RUN apt-get update -y && apt-get install -y --no-install-recommends \
      ca-certificates curl openbabel libopenbabel-dev \
      libgomp1 libgl1 libglib2.0-0 libxrender1 libxext6 \
    && rm -rf /var/lib/apt/lists/*

# Install AutoDock Vina v1.2.7 (fast CPU docking on Cloud Run)
RUN curl -fL --retry 3 -o /usr/local/bin/vina \
      https://github.com/ccsb-scripps/AutoDock-Vina/releases/download/v1.2.7/vina_1.2.7_linux_x86_64 \
    && chmod +x /usr/local/bin/vina

# Python chemistry & structural biology stack
RUN pip install --no-cache-dir rdkit biopython numpy pandas scipy requests

WORKDIR /app
COPY pipeline.py zero_prep.py app.py cli.py references.json /app/
COPY static /app/static
COPY dummy_data /app/dummy_data
COPY benchmark_1stp /app/benchmark_1stp

RUN mkdir -p /app/outputs /app/uploads

ENV PORT=8080
EXPOSE 8080
CMD ["sh", "-c", "python app.py --host 0.0.0.0 --port ${PORT}"]
