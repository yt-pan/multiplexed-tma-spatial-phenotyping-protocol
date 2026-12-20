param(
    [string[]]$Methods = @("cellsam"),
    [string]$EnvRoot,
    [string]$Python310 = "python",
    [string]$MediarSource,
    [string]$MediarCommit = "0c936141292f76b54cfec9936b8936814b055029",
    [string]$CelloTypePython = "python",
    [switch]$DownloadCelloType,
    [string[]]$CelloTypeFiles = @("tissuenet_model_0019999.pth")
)

$ErrorActionPreference = "Stop"
$env:PIP_NO_CACHE_DIR = "1"
$ProtocolRoot = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
if (-not $EnvRoot) { $EnvRoot = Join-Path $ProtocolRoot '..\comet-env' }
$valid = @("cellsam", "cellpose-sam", "cellpose", "stardist", "mediar", "instanseg", "evaluator", "cellotype")
if ($Methods -contains "all") { $Methods = $valid }
$Methods = $Methods | ForEach-Object { $_.ToLowerInvariant() } | Select-Object -Unique
$unknown = $Methods | Where-Object { $_ -notin $valid }
if ($unknown) { throw "Unknown method(s): $($unknown -join ', '). Choose from $($valid -join ', ') or all." }

New-Item -ItemType Directory -Force $EnvRoot | Out-Null

function Invoke-CheckedCommand {
    param(
        [Parameter(Mandatory = $true)][string]$Executable,
        [Parameter(ValueFromRemainingArguments = $true)][object[]]$Arguments
    )
    & $Executable @Arguments
    $exitCode = $LASTEXITCODE
    if ($exitCode -ne 0) {
        throw "Command failed with exit code $exitCode`: $Executable $($Arguments -join ' ')"
    }
}

function New-Python310Environment([string]$Name) {
    $path = Join-Path $EnvRoot $Name
    if (-not (Test-Path (Join-Path $path 'Scripts\python.exe'))) {
        Invoke-CheckedCommand $Python310 -m venv $path
    }
    return (Join-Path $path 'Scripts\python.exe')
}

function Install-Requirements([string]$Name, [string]$RequirementsFile) {
    $python = New-Python310Environment $Name
    Invoke-CheckedCommand $python -m pip install --upgrade pip
    Invoke-CheckedCommand $python -m pip install -r (Join-Path $ProtocolRoot $RequirementsFile)
    Write-Host "Installed $Name in $python"
}

foreach ($method in $Methods) {
    switch ($method) {
        "cellsam" {
            $python = New-Python310Environment "cellsam"
            Invoke-CheckedCommand $python -m pip install --upgrade pip
            Invoke-CheckedCommand $python -m pip install -r (Join-Path $ProtocolRoot 'docs/requirements-cellsam-python310.txt')
            Invoke-CheckedCommand $python -m pip install --no-deps --index-url https://download.pytorch.org/whl/cu128 torch==2.7.0+cu128 torchvision==0.22.0+cu128
            Invoke-CheckedCommand $python -m pip install --no-deps https://github.com/facebookresearch/segment-anything/archive/dca509fe793f601edb92606367a655c15ac00fdf.zip https://github.com/vanvalenlab/cellSAM/archive/b7ece01ca2a3b6110dc459ce28605fc3b84a3d1d.zip
            Write-Host "Installed CellSAM. Obtain cellsam_base_v1.1.pt separately and verify its registry hash."
        }
        "cellpose-sam" {
            $python = New-Python310Environment "cellpose"
            Invoke-CheckedCommand $python -m pip install --upgrade pip
            Invoke-CheckedCommand $python -m pip install --no-deps -r (Join-Path $ProtocolRoot 'docs/requirements-cellpose-python310.txt')
            Invoke-CheckedCommand $python -m pip install --no-deps --index-url https://download.pytorch.org/whl/cu126 torch==2.7.0+cu126 torchvision==0.22.0+cu126
            Write-Host "Installed Cellpose-SAM. The cpsam model is obtained on first use and is recorded in the registry."
        }
        "cellpose" { Install-Requirements "cellpose-legacy" 'docs/requirements-cellpose-legacy-python310.txt' }
        "stardist" { Install-Requirements "stardist" 'docs/requirements-stardist-python310.txt' }
        "mediar" {
            $mediarWasCloned = $false
            if (-not $MediarSource) {
                $MediarSource = Join-Path $EnvRoot 'mediar-source'
                if (-not (Test-Path (Join-Path $MediarSource '.git'))) {
                    Invoke-CheckedCommand git clone https://github.com/joonkeekim/mediar-napari.git $MediarSource
                    $mediarWasCloned = $true
                }
            }
            $MediarSource = (Resolve-Path $MediarSource).Path
            if (-not (Test-Path (Join-Path $MediarSource '.git'))) {
                throw "MEDIAR source must be a git checkout so the source commit can be verified: $MediarSource"
            }
            if ($mediarWasCloned) {
                Invoke-CheckedCommand git -C $MediarSource checkout --detach $MediarCommit
            }
            $mediarActualCommit = (& git -C $MediarSource rev-parse HEAD).Trim()
            if ($LASTEXITCODE -ne 0 -or $mediarActualCommit -ne $MediarCommit) {
                throw "MEDIAR source commit mismatch. Expected $MediarCommit, found $mediarActualCommit"
            }
            if (-not (Test-Path (Join-Path $MediarSource 'requirements.txt'))) {
                throw "MEDIAR source does not contain requirements.txt: $MediarSource"
            }
            $python = New-Python310Environment "mediar"
            Invoke-CheckedCommand $python -m pip install --upgrade pip
            Invoke-CheckedCommand $python -m pip install -r (Join-Path $MediarSource 'requirements.txt')
            Invoke-CheckedCommand $python -m pip install napari napari-plugin-engine PyQt5
            Invoke-CheckedCommand $python -m pip install --editable $MediarSource
            Write-Host "Installed MEDIAR source commit $MediarCommit from $MediarSource in $python"
        }
        "instanseg" { Install-Requirements "instanseg" 'docs/requirements-instanseg-python310.txt' }
        "evaluator" { Install-Requirements "cellsegmentationevaluator" 'docs/requirements-cellsegmentationevaluator-python310.txt' }
        "cellotype" {
            Write-Host "CelloType installation is platform-specific and is not installed into the Windows venv bundle."
            Write-Host "Use the official Python 3.8/Linux instructions in docs/SEGMENTATION_INSTALL.md."
            if (-not $DownloadCelloType) { break }
            $root = Join-Path $EnvRoot 'CelloType'
            if (-not (Test-Path (Join-Path $root '.git'))) {
                Invoke-CheckedCommand git clone https://github.com/maxpmx/CelloType.git $root
            }
            Push-Location $root
            try { Invoke-CheckedCommand $CelloTypePython download.py @CelloTypeFiles --output-root $root }
            finally { Pop-Location }
        }
    }
}

Write-Host "Environment setup finished. Model weights are intentionally not downloaded unless -DownloadCelloType is supplied."
