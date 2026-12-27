# Deploy GNINA-to-MD Scientific Studio (Full Python + GNINA + RDKit backend) to Google Cloud Run
param(
    [Parameter(Mandatory=$false)]
    [string]$ProjectId = "",
    [Parameter(Mandatory=$false)]
    [string]$Region = "us-central1",
    [Parameter(Mandatory=$false)]
    [string]$ServiceName = "gnina-md-studio"
)

$ErrorActionPreference = "Stop"
Set-Location $PSScriptRoot

if (-not (Get-Command gcloud -ErrorAction SilentlyContinue)) {
    $cand = "$env:LOCALAPPDATA\Google\Cloud SDK\google-cloud-sdk\bin"
    if (Test-Path $cand) { $env:PATH = "$cand;$env:PATH" }
}

if (-not (Get-Command gcloud -ErrorAction SilentlyContinue)) {
    throw "Google Cloud SDK (gcloud) not found. Install via: winget install --id Google.CloudSDK -e"
}

Write-Host "[1/3] Signing into Google Cloud..."
gcloud auth login

if (-not $ProjectId) {
    gcloud projects list
    $ProjectId = Read-Host "Enter your Google Cloud Project ID (billing must be enabled)"
}
gcloud config set project $ProjectId

Write-Host "[2/3] Enabling Cloud Run & Cloud Build APIs..."
gcloud services enable run.googleapis.com cloudbuild.googleapis.com artifactregistry.googleapis.com

Write-Host "[3/3] Building container & deploying to Cloud Run ($Region)..."
gcloud run deploy $ServiceName `
    --source . `
    --region $Region `
    --allow-unauthenticated `
    --port 8765 `
    --memory 4Gi `
    --cpu 2

Write-Host "[DONE] Cloud Run service deployed!"
