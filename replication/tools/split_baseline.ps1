# Splits Baseline_economy.mat into 200 MB pieces (part1, part2, ...) so they can be sent to Claude. The original file is not changed.
# Usage: right-click this file -> "Run with PowerShell"   (or paste its contents into a PowerShell window)
$src  = Join-Path $PSScriptRoot "inputs\ex1_tv\data\Baseline_economy.mat"
$dstD = Join-Path $PSScriptRoot "inputs\ex1_tv\data\parts"
if (-not (Test-Path $src)) { Write-Host "Not found: $src"; Read-Host "Press Enter to close"; exit 1 }
New-Item -ItemType Directory -Force -Path $dstD | Out-Null
$chunk = 200MB
$in  = [System.IO.File]::OpenRead($src)
$buf = New-Object byte[] (16MB)
$i = 0
while ($in.Position -lt $in.Length) {
    $i++
    $out = [System.IO.File]::Create((Join-Path $dstD ("Baseline_economy.part{0}" -f $i)))
    $left = $chunk
    while ($left -gt 0) {
        $n = $in.Read($buf, 0, [Math]::Min($buf.Length, $left))
        if ($n -le 0) { break }
        $out.Write($buf, 0, $n); $left -= $n
    }
    $out.Close()
}
$in.Close()
Write-Host "Done: $i parts written to $dstD"
Read-Host "Press Enter to close"
