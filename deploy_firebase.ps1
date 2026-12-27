# Deploy GNINA-to-MD Scientific Studio to Google Firebase Hosting
param(
    [Parameter(Mandatory=$false)]
    [string]$ProjectId = ""
)

$ErrorActionPreference = "Stop"
Set-Location $PSScriptRoot

# Rebuild clean static bundle
python build_publish.py

# Ensure Node/npx on PATH in current session
if (-not (Get-Command npx -ErrorAction SilentlyContinue)) {
    $env:PATH = "C:\Program Files\nodejs;$env:PATH"
}

Write-Host "[1/3] Checking Firebase CLI..."
npx -y firebase-tools@latest --version

Write-Host "[2/3] Authenticating (follow browser prompt if not signed in)..."
npx -y firebase-tools@latest login

if (-not $ProjectId) {
    $ProjectId = Read-Host "Enter your Firebase Project ID (or leave blank to run projects:list)"
    if (-not $ProjectId) {
        npx -y firebase-tools@latest projects:list
        $ProjectId = Read-Host "Paste the Firebase Project ID to deploy to"
    }
}

Write-Host "[3/3] Deploying public/ to Firebase Hosting ($ProjectId)..."
npx -y firebase-tools@latest deploy --only hosting --project $ProjectId
Write-Host "[DONE] Live site: https://$ProjectId.web.app  |  Installer: https://$ProjectId.web.app/install.html"
