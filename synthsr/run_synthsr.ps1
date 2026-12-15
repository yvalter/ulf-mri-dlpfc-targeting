# Downloads the 64 mT HFC isotropic T1w + T2w scans of OpenNeuro ds006557 v1.0.2
# and runs SynthSR (FreeSurfer 7.4.1, low-field model) on each one inside Docker.
# Safe to re-run: verified downloads and finished SynthSR outputs are skipped.
#
# Layout (next to this script):
#   lowfield\sub-HYPExx\*_acq-iso_T1w.nii / _T2w.nii       64 mT inputs (2.34 / 2.25 mm iso)
#   output\sub-HYPExx\*_acq-iso_T1w_SynthSR.nii             1 mm synthetic MPRAGE from the T1w
#   output\sub-HYPExx\*_acq-iso_T2w_SynthSR.nii             1 mm synthetic MPRAGE from the T2w
#                                                           (SynthSR always outputs T1/MPRAGE contrast)
#   logs\                                                   docker + SynthSR console output
#   progress.txt                                            one line per step

$ErrorActionPreference = 'Stop'
$ProgressPreference    = 'SilentlyContinue'
[Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12

$root     = Split-Path -Parent $MyInvocation.MyCommand.Path
$image    = 'freesurfer/freesurfer:7.4.1'
$inDir    = Join-Path $root 'lowfield'
$outDir   = Join-Path $root 'output'
$logDir   = Join-Path $root 'logs'
$progress = Join-Path $root 'progress.txt'
$threads  = [Math]::Min([Environment]::ProcessorCount, 8)
New-Item -ItemType Directory -Force -Path $inDir, $outDir, $logDir | Out-Null

function Log($msg) {
    $line = '{0}  {1}' -f (Get-Date -Format 'yyyy-MM-dd HH:mm:ss'), $msg
    Write-Host $line
    Add-Content -Path $progress -Value $line
}

function Expand-Gzip($src, $dst) {
    $in  = [IO.File]::OpenRead($src)
    $gz  = New-Object IO.Compression.GZipStream($in, [IO.Compression.CompressionMode]::Decompress)
    $out = [IO.File]::Create($dst)
    try { $gz.CopyTo($out) } finally { $out.Close(); $gz.Close(); $in.Close() }
}

# Runs a native command with output teed to a log; stderr is not treated as an error.
function Run-Native([string]$exe, [string[]]$argList, [string]$logFile) {
    $ErrorActionPreference = 'Continue'
    & $exe @argList 2>&1 | ForEach-Object { "$_" } | Tee-Object -FilePath $logFile -Append | Out-Host
    return $LASTEXITCODE
}

$rows = Import-Csv (Join-Path $root 'manifest_lowfield.csv')
Log "START: $($rows.Count) low-field files"

# ---------- 1. Download, verify SHA256, decompress to .nii ----------
foreach ($r in $rows) {
    $subDir = Join-Path $inDir $r.subject
    New-Item -ItemType Directory -Force -Path $subDir | Out-Null
    $nii = Join-Path $subDir ($r.filename -replace '\.gz$', '')
    if (Test-Path $nii) { continue }
    $gzPath = Join-Path $subDir $r.filename
    $ok = $false
    for ($try = 1; $try -le 3 -and -not $ok; $try++) {
        try {
            Invoke-WebRequest -Uri $r.url -OutFile $gzPath -UseBasicParsing
            if ((Get-FileHash -Algorithm SHA256 $gzPath).Hash.ToLower() -eq $r.sha256) { $ok = $true }
            else { Log "  checksum mismatch $($r.filename) (try $try)" }
        } catch { Log "  download error $($r.filename) (try $try): $($_.Exception.Message)" }
    }
    if (-not $ok) { Log "DOWNLOAD FAILED $($r.filename)"; continue }
    Expand-Gzip $gzPath "$nii.part"
    Move-Item "$nii.part" $nii
    Remove-Item $gzPath
    Log "downloaded $($r.subject) $($r.kind)"
}
Log "DOWNLOADS DONE: $((Get-ChildItem $inDir -Recurse -Filter *.nii).Count) .nii files"

# ---------- 2. Make sure Docker Desktop is running ----------
$docker = (Get-Command docker -ErrorAction SilentlyContinue).Source
if (-not $docker) { $docker = Join-Path $env:ProgramFiles 'Docker\Docker\resources\bin\docker.exe' }
if (-not (Test-Path $docker)) { Log "STOPPED: docker.exe not found"; exit 1 }

function Docker-Up { $ErrorActionPreference = 'Continue'; & $docker info *> $null; return ($LASTEXITCODE -eq 0) }
if (-not (Docker-Up)) {
    Log "starting Docker Desktop"
    $dd = @((Join-Path $env:LOCALAPPDATA 'Programs\DockerDesktop\Docker Desktop.exe'),
            (Join-Path $env:ProgramFiles 'Docker\Docker\Docker Desktop.exe')) |
          Where-Object { Test-Path $_ } | Select-Object -First 1
    if ($dd) { Start-Process $dd } else { Log "  Docker Desktop.exe not found; please start Docker Desktop yourself" }
    for ($i = 0; $i -lt 60 -and -not (Docker-Up); $i++) { Start-Sleep 10 }
    if (-not (Docker-Up)) {
        Log "STOPPED: Docker Desktop did not start within 10 minutes (it may be waiting for you to accept a prompt)"
        exit 1
    }
}
Log "Docker is running"

# ---------- 3. Pull the FreeSurfer image (several GB, first time only) ----------
$ErrorActionPreference = 'Continue'
& $docker image inspect $image *> $null
$have = ($LASTEXITCODE -eq 0)
$ErrorActionPreference = 'Stop'
if (-not $have) {
    Log "pulling $image (several GB, this can take a while)"
    $rc = Run-Native $docker @('pull', $image) (Join-Path $logDir 'docker_pull.log')
    if ($rc -ne 0) { Log "STOPPED: docker pull failed (see logs\docker_pull.log)"; exit 1 }
}
Log "image ready: $image"

# ---------- 4. SynthSR, one file at a time ----------
$inputs = Get-ChildItem $inDir -Recurse -Filter '*_acq-iso_T?w.nii' | Sort-Object FullName
$first  = $true
foreach ($f in $inputs) {
    $sub     = $f.Directory.Name
    $subOut  = Join-Path $outDir $sub
    New-Item -ItemType Directory -Force -Path $subOut | Out-Null
    $outName = $f.BaseName + '_SynthSR.nii'
    if (Test-Path (Join-Path $subOut $outName)) { continue }
    $log = Join-Path $logDir ($f.BaseName + '.log')
    Log "SynthSR START $($f.Name)"
    $rc = Run-Native $docker @('run', '--rm', '-v', "${root}:/data", $image,
            'mri_synthsr', '--i', "/data/lowfield/$sub/$($f.Name)", '--o', "/data/output/$sub/$outName",
            '--threads', "$threads", '--lowfield') $log
    if (Test-Path (Join-Path $subOut $outName)) { Log "SynthSR DONE $outName" }
    else {
        Log "SYNTHSR FAILED $($f.Name) (exit $rc, see logs\$($f.BaseName).log)"
        if ($first) {
            $txt = Get-Content $log -Raw
            if ($txt -match 'licen[cs]e') { Log "STOPPED: FreeSurfer asks for a license file" }
            else { Log "STOPPED: the first SynthSR run failed, so the rest were not attempted" }
            exit 1
        }
    }
    $first = $false
}

$done = (Get-ChildItem $outDir -Recurse -Filter '*_SynthSR.nii').Count
Log "ALL DONE: $done SynthSR outputs"
