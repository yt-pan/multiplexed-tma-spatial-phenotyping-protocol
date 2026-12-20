param(
    [string[]]$Methods = @("cellsam"),
    [string]$EnvRoot = "$(Join-Path (Get-Location) '..\comet-env')",
    [string]$Python310 = "python",
    [switch]$DownloadCelloType,
    [string[]]$CelloTypeFiles = @("tissuenet_model_0019999.pth")
)

$ErrorActionPreference = "Stop"
$valid = @("cellsam", "cellpose-sam", "cellpose", "stardist", "mediar", "instanseg", "evaluator", "cellotype")
if ($Methods -contains "all") { $Methods = $valid }
$Methods = $Methods | ForEach-Object { $_.ToLowerInvariant() } | Select-Object -Unique
$unknown = $Methods | Where-Object { $_ -notin $valid }
if ($unknown) { throw "Unknown method(s): $($unknown -join ', '). Choose from $($valid -join ', ') or all." }

New-Item -ItemType Directory -Force $EnvRoot | Out-Null

function New-Python310Environment([string]$Name) {
    $path = Join-Path $EnvRoot $Name
    if (-not (Test-Path (Join-Path $path 'Scripts\python.exe'))) {
        & $Python310 -m venv $path
    }
    return (Join-Path $path 'Scripts\python.exe')
}

function Install-Requirements([string]$Name, [string]$RequirementsFile) {
    $python = New-Python310Environment $Name
    & $python -m pip install --upgrade pip
    & $python -m pip install -r (Join-Path (Get-Location) $RequirementsFile)
    Write-Host "Installed $Name in $python"
}

foreach ($method in $Methods) {
    switch ($method) {
        "cellsam" {
            $python = New-Python310Environment "cellsam"
            & $python -m pip install --upgrade pip
            & $python -m pip install -r (Join-Path (Get-Location) 'docs/requirements-cellsam-python310.txt')
            & $python -m pip install --no-deps --index-url https://download.pytorch.org/whl/cu128 torch==2.7.0+cu128 torchvision==0.22.0+cu128
            & $python -m pip install --no-deps https://github.com/facebookresearch/segment-anything/archive/dca509fe793f601edb92606367a655c15ac00fdf.zip https://github.com/vanvalenlab/cellSAM/archive/b7ece01ca2a3b6110dc459ce28605fc3b84a3d1d.zip
            Write-Host "Installed CellSAM. Obtain cellsam_base_v1.1.pt separately and verify its registry hash."
        }
        "cellpose-sam" {
            $python = New-Python310Environment "cellpose"
            & $python -m pip install --upgrade pip
            & $python -m pip install --no-deps -r (Join-Path (Get-Location) 'docs/requirements-cellpose-python310.txt')
            & $python -m pip install --no-deps --index-url https://download.pytorch.org/whl/cu126 torch==2.7.0+cu126 torchvision==0.22.0+cu126
            Write-Host "Installed Cellpose-SAM. The cpsam model is obtained on first use and is recorded in the registry."
        }
        "cellpose" { Install-Requirements "cellpose-legacy" 'docs/requirements-cellpose-legacy-python310.txt' }
        "stardist" { Install-Requirements "stardist" 'docs/requirements-stardist-python310.txt' }
        "mediar" { Install-Requirements "mediar" 'docs/requirements-mediar-python310.txt' }
        "instanseg" { Install-Requirements "instanseg" 'docs/requirements-instanseg-python310.txt' }
        "evaluator" { Install-Requirements "cellsegmentationevaluator" 'docs/requirements-cellsegmentationevaluator-python310.txt' }
        "cellotype" {
            Write-Host "CelloType installation is platform-specific and is not installed into the Windows venv bundle."
            Write-Host "Use the official Python 3.8/Linux instructions in docs/SEGMENTATION_INSTALL.md."
            if (-not $DownloadCelloType) { break }
            $root = Join-Path $EnvRoot 'CelloType'
            if (-not (Test-Path (Join-Path $root '.git'))) { git clone https://github.com/maxpmx/CelloType.git $root }
            Push-Location $root
            try { & python download.py @CelloTypeFiles --output-root $root }
            finally { Pop-Location }
        }
    }
}

Write-Host "Environment setup finished. Model weights are intentionally not downloaded unless -DownloadCelloType is supplied."
