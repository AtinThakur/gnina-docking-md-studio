FROM python:3.12-slim

ENV DEBIAN_FRONTEND=noninteractive
ENV PYTHONDONTWRITEBYTECODE=1
ENV PYTHONUNBUFFERED=1

RUN apt-get update -y && apt-get install -y --no-install-recommends \
      ca-certificates curl wget openbabel libopenbabel-dev \
      libgomp1 libgl1 libglib2.0-0 libxrender1 libxext6 \
    && rm -rf /var/lib/apt/lists/*

# Install GNINA v1.3 + AutoDock Vina v1.2.7
RUN curl -fL --retry 3 -o /usr/local/bin/gnina \
      https://github.com/gnina/gnina/releases/download/v1.3/gnina \
    && chmod +x /usr/local/bin/gnina \
    && curl -fL --retry 3 -o /usr/local/bin/vina \
      https://github.com/ccsb-scripps/AutoDock-Vina/releases/download/v1.2.7/vina_1.2.7_linux_x86_64 \
    && chmod +x /usr/local/bin/vina

RUN pip install --no-cache-dir rdkit biopython numpy pandas scipy requests

WORKDIR /app
COPY . /app

EXPOSE 8765
CMD ["python", "app.py", "--host", "0.0.0.0", "--port", "8765"]
