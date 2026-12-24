# Measure the test-built runner. Artifacts stay outside the checkout.
param(
    [string]$OutputDir = "D:\Temp_Test\RustMath_test\temp_test\test_x\rustmath_x\universal_x",
    [ValidateRange(1, 25)][int]$Runs = 5
)
$ErrorActionPreference = 'Stop'
$null = New-Item -ItemType Directory -Force -Path $OutputDir
$OutputDir = (Resolve-Path -LiteralPath $OutputDir).Path
$runner = Join-Path $OutputDir 'cargo_x\debug\lab.exe'
if (!(Test-Path -LiteralPath $runner)) { throw "Run cargo test first. Missing $runner" }
$samples = foreach ($iteration in 1..$Runs) {
    $path = Join-Path $OutputDir "lab-$iteration.json"
    $proc = Start-Process -FilePath $runner -WindowStyle Hidden -RedirectStandardOutput $path -RedirectStandardError (Join-Path $OutputDir "lab-$iteration.log") -PassThru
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
    [pscustomobject]@{ Iteration=$iteration; TimeUs=$result.counts.elapsed_us; PeakBytes=$peak; Path=$path }
    $proc.Dispose()
}
$middle = @($samples | Sort-Object TimeUs)[[int][Math]::Floor($Runs/2)]
$data = Get-Content -LiteralPath $middle.Path -Raw -Encoding UTF8 | ConvertFrom-Json
$data | Add-Member -NotePropertyName measurements -NotePropertyValue @($samples)
$data | ConvertTo-Json -Depth 20 | Set-Content -LiteralPath (Join-Path $OutputDir 'report.json') -Encoding UTF8
$lines = @(
    '# RustMath Universal Solver'
    ''
    "$Runs ölçüm, debug profili. Toplam çözüm süresine göre ortadaki koşu gösteriliyor."
    ''
    "Referansla eşleşme $($data.counts.matched)/$($data.counts.total). Yanlış kesin sonuç $($data.counts.wrong). Beklentiyle uyuşmayan diğer yanıtlar $($data.counts.unresolved)."
    ''
    "Çözüm $($data.statuses.Solved), çözüm yok $($data.statuses.NoSolution), kısmi $($data.statuses.Partial), geçersiz girdi $($data.statuses.Invalid)."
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
    '| Koşu | Çözüm süresi (ms) | Gözlenen en yüksek süreç belleği (MiB) |'
    '|---|---:|---:|'
    foreach ($s in $samples) {
        "| $($s.Iteration) | $($s.TimeUs/1000) | $([Math]::Round($s.PeakBytes/1MB,2)) |"
    }
    ''
    'Süreler ayrıştırma, çözüm ve doğrulamayı kapsar. Referans karşılaştırması ve JSON yazımı hariçtir. Bellek örnekleri 10 ms aralıkla alınan süreç çalışma kümesi tepe değerleridir. Test verisi ve raporlama belleğe dahildir.'
    ''
    'Küme belirli soru ailelerinden üretilmiştir. Yerel minimum adayı ve beklenen hatalar da eşleşme sayılır. Bu oran genel matematik başarısını ölçmez.'
)
$lines | Set-Content -LiteralPath (Join-Path $OutputDir 'report.md') -Encoding UTF8
$samples | Format-Table
