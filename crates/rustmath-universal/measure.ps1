# Measure the test-built runner. Artifacts stay outside the checkout.
param(
    [string]$OutputDir = "D:\Temp_Test\RustMath_test\temp_test\test_x\rustmath_x\universal_x",
    [ValidateRange(1, 25)][int]$Runs = 5,
    [string]$LargeInput,
    [ValidateRange(1, 32)][int]$Jobs = 4
)
$ErrorActionPreference = 'Stop'
$null = New-Item -ItemType Directory -Force -Path $OutputDir
$OutputDir = (Resolve-Path -LiteralPath $OutputDir).Path
$runner = Join-Path $OutputDir 'cargo_x\debug\lab.exe'
if (!(Test-Path -LiteralPath $runner)) { throw "Run cargo test first. Missing $runner" }
$runnerOptions = @{}
$prefix = ''
if ($LargeInput) {
    $cases = (Resolve-Path -LiteralPath $LargeInput).Path
    $runnerOptions.ArgumentList = @('--large', ('"' + $cases + '"'), $Jobs)
    $prefix = 'large-'
}
$samples = foreach ($iteration in 1..$Runs) {
    $path = Join-Path $OutputDir "$($prefix)lab-$iteration.json"
    $proc = Start-Process -FilePath $runner @runnerOptions -WindowStyle Hidden -RedirectStandardOutput $path -RedirectStandardError (Join-Path $OutputDir "$($prefix)lab-$iteration.log") -PassThru
    $peak = 0L
    while (!$proc.WaitForExit(10)) {
        $proc.Refresh()
        if (!$proc.HasExited) {
            try { $peak = [Math]::Max($peak, $proc.PeakWorkingSet64) }
            catch [System.InvalidOperationException] { if (!$proc.HasExited) { throw } }
        }
    }
    $proc.WaitForExit()
    if ($proc.ExitCode -ne 0) { throw "Reference mismatch or lab failure. Inspect $path" }
    $result = Get-Content -LiteralPath $path -Raw -Encoding UTF8 | ConvertFrom-Json
    [pscustomobject]@{ Iteration=$iteration; TimeUs=$result.counts.elapsed_us; WallMs=$result.elapsed_ms; PeakBytes=$peak; Path=$path }
    $proc.Dispose()
}
$middle = @($samples | Sort-Object WallMs)[[int][Math]::Floor($Runs/2)]
$data = Get-Content -LiteralPath $middle.Path -Raw -Encoding UTF8 | ConvertFrom-Json
$data | Add-Member -NotePropertyName measurements -NotePropertyValue @($samples)
$data | ConvertTo-Json -Depth 20 | Set-Content -LiteralPath (Join-Path $OutputDir "$($prefix)report.json") -Encoding UTF8
$lines = @(
    '# RustMath Universal Solver'
    ''
    "$Runs ölçüm, debug profili. Geçen süreye göre ortadaki koşu gösteriliyor. İşçi sayısı $($data.workers)."
    ''
    "Referansla eşleşme $($data.counts.matched)/$($data.counts.total). Yanlış kesin sonuç $($data.counts.wrong). Beklentiyle uyuşmayan diğer yanıtlar $($data.counts.unresolved)."
    ''
    "Çözüm $([int]$data.statuses.Solved), çözüm yok $([int]$data.statuses.NoSolution), kısmi $([int]$data.statuses.Partial), geçersiz girdi $([int]$data.statuses.Invalid)."
    ''
    "Geçen süre $($data.elapsed_ms) ms. Rust bellek ayırıcısının izlediği tepe kullanım $($data.peak_heap_bytes) bayt."
    if ($data.engine_probe) {
        $probe = $data.engine_probe
        "Ayrı motor kontrolünde $($probe.points) noktada $($probe.cold.backend) $($probe.cold.eval_ns) ns, $($probe.hot.backend) $($probe.hot.eval_ns) ns sürdü."
    }
    ''
    "Soru başına medyan $($data.time_ns.median/1000) µs, p95 $($data.time_ns.p95/1000) µs. En yavaş soru $($data.time_ns.slowest)."
    ''
    '| Grup | Soru | Eşleşen | Kısmi | Toplam ms |'
    '|---|---:|---:|---:|---:|'
    foreach ($prop in $data.groups.PSObject.Properties) {
        $g = $prop.Value
        "| $($prop.Name) | $($g.total) | $($g.matched) | $($g.partial) | $($g.elapsed_us/1000) |"
    }
    ''
    '| Koşu | Geçen süre (ms) | İşçi süreleri toplamı (ms) | Gözlenen en yüksek süreç belleği (MiB) |'
    '|---|---:|---:|---:|'
    foreach ($s in $samples) {
        "| $($s.Iteration) | $($s.WallMs) | $($s.TimeUs/1000) | $([Math]::Round($s.PeakBytes/1MB,2)) |"
    }
    ''
    'İşçi süreleri ayrıştırma, çözüm ve doğrulamayı kapsar. Geçen süre referans okuma ve karşılaştırmayı da içerir. Bellek örnekleri 10 ms aralıkla alınan süreç çalışma kümesi tepe değerleridir. Test verisi ve raporlama belleğe dahildir.'
    ''
    'Küme belirli soru ailelerinden üretilmiştir. Yerel minimum adayı ve beklenen hatalar da eşleşme sayılır. Bu oran genel matematik başarısını ölçmez.'
)
$lines | Set-Content -LiteralPath (Join-Path $OutputDir "$($prefix)report.md") -Encoding UTF8
$samples | Format-Table
