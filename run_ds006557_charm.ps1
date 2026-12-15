# Downloads the 3T (ses-GE) T1w + T2w NIfTI files of OpenNeuro ds006557 v1.0.2
# and runs SimNIBS charm on every subject with both volumes.
# Safe to re-run: verified downloads and finished meshes are skipped.
#
# Layout (next to this script):
#   nifti\sub-HYPExx\*.nii         decompressed T1w / T2w volumes
#   charm\m2m_sub-HYPExx\          charm output (head mesh = sub-HYPExx.msh)
#   charm\logs\sub-HYPExx.log      console output of each charm run
#   progress.txt                   one line per step, for checking progress

$ErrorActionPreference = 'Stop'
$ProgressPreference    = 'SilentlyContinue'
[Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12

$root     = Split-Path -Parent $MyInvocation.MyCommand.Path
$charm    = if ($env:SIMNIBS_CHARM) { $env:SIMNIBS_CHARM } else { Join-Path $env:USERPROFILE 'SimNIBS-4.5\bin\charm.cmd' }
$niftiDir = Join-Path $root 'nifti'
$charmDir = Join-Path $root 'charm'
$logDir   = Join-Path $charmDir 'logs'
$progress = Join-Path $root 'progress.txt'
New-Item -ItemType Directory -Force -Path $niftiDir, $charmDir, $logDir | Out-Null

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

$rows = Import-Csv (Join-Path $root 'manifest.csv')
Log "START: $($rows.Count) files, $((($rows | Select-Object -ExpandProperty subject -Unique)).Count) subjects"

# ---------- 1. Download, verify SHA256, decompress to .nii ----------
foreach ($r in $rows) {
    $subDir = Join-Path $niftiDir $r.subject
    New-Item -ItemType Directory -Force -Path $subDir | Out-Null
    $nii = Join-Path $subDir ($r.filename -replace '\.gz$', '')
    if (Test-Path $nii) { continue }
    $gzPath = Join-Path $subDir $r.filename
    $ok = $false
    for ($try = 1; $try -le 3 -and -not $ok; $try++) {
        try {
            Invoke-WebRequest -Uri $r.url -OutFile $gzPath -UseBasicParsing
            $hash = (Get-FileHash -Algorithm SHA256 $gzPath).Hash.ToLower()
            if ($hash -eq $r.sha256) { $ok = $true } else { Log "  checksum mismatch $($r.filename) (try $try)" }
        } catch { Log "  download error $($r.filename) (try $try): $($_.Exception.Message)" }
    }
    if (-not $ok) { Log "DOWNLOAD FAILED $($r.filename)"; continue }
    Expand-Gzip $gzPath "$nii.part"
    Move-Item "$nii.part" $nii
    Remove-Item $gzPath
    Log "downloaded $($r.subject) $($r.kind)"
}
Log "DOWNLOADS DONE: $((Get-ChildItem $niftiDir -Recurse -Filter *.nii).Count) .nii files"

# ---------- 2. charm, one subject at a time ----------
# Pass 1 uses default settings. A subject that has no mesh after pass 1 is retried
# in pass 2 with charm_lowmem.ini (surfaces built one hemisphere at a time instead
# of two in parallel), resuming from --surfaces when segmentation already finished.
# A subject left over from an earlier failed launch goes straight to low-memory mode.
$lowmem   = Join-Path $root 'charm_lowmem.ini'
$subjects = $rows | Select-Object -ExpandProperty subject -Unique | Sort-Object

function Run-Charm($sub, [string[]]$charmArgs, $logName) {
    Push-Location $charmDir
    $ErrorActionPreference = 'Continue'   # charm logs to stderr; don't treat that as an error
    try {
        & $charm @charmArgs 2>&1 | Tee-Object -FilePath (Join-Path $logDir $logName)
    } catch { Log "  charm error $sub : $($_.Exception.Message)" }
    Pop-Location
    $ErrorActionPreference = 'Stop'
}

foreach ($pass in 1, 2) {
    foreach ($sub in $subjects) {
        $m2m = Join-Path $charmDir "m2m_$sub"
        $msh = Join-Path $m2m "$sub.msh"
        if (Test-Path $msh) { if ($pass -eq 1) { Log "skip $sub (mesh exists)" }; continue }
        $t1 = Get-ChildItem (Join-Path $niftiDir $sub) -Filter '*_T1w.nii' | Select-Object -First 1
        $t2 = Get-ChildItem (Join-Path $niftiDir $sub) -Filter '*_T2w.nii' | Select-Object -First 1
        if (-not $t1 -or -not $t2) { if ($pass -eq 1) { Log "CHARM SKIPPED $sub (missing T1w or T2w)" }; continue }

        $retry  = ($pass -eq 2) -or (Test-Path $m2m)   # earlier attempt failed -> low-memory mode
        $segOk  = Test-Path (Join-Path $m2m 'label_prep\tissue_labeling_upsampled.nii.gz')
        if (-not $retry) {
            Log "charm START $sub"
            Run-Charm $sub @($sub, $t1.FullName, $t2.FullName, '--forcerun') "$sub.log"
        } elseif ($segOk) {
            Log "charm RETRY $sub (low-memory, resuming at surfaces)"
            Run-Charm $sub @($sub, '--surfaces', '--mesh', '--usesettings', $lowmem) "$sub.retry$pass.log"
        } else {
            Log "charm RETRY $sub (low-memory, full rerun)"
            Run-Charm $sub @($sub, $t1.FullName, $t2.FullName, '--forcerun', '--usesettings', $lowmem) "$sub.retry$pass.log"
        }
        if (Test-Path $msh) { Log "charm DONE $sub" }
        else { Log "CHARM FAILED $sub (pass $pass; see charm\logs\)" }
    }
}

$done = (Get-ChildItem $charmDir -Recurse -Filter 'sub-*.msh' | Where-Object { $_.Directory.Name -like 'm2m_*' }).Count
Log "ALL DONE: $done head meshes"
