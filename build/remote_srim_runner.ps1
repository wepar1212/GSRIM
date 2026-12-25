param(
    [Parameter(Mandatory=$true)][string]$SrimDirectory,
    [switch]$AllCases,
    [string[]]$CaseId = @(),
    [int]$TimeoutMinutes = 30
)
$ErrorActionPreference = 'Stop'
$taskRoot = $PSScriptRoot
$taskOwnedProc = $null
$taskMutex = [Threading.Mutex]::new($false, 'Local\GSRIM_Remote_SRIM_Benchmark')
if (-not $taskMutex.WaitOne(0)) { throw 'Another copy of this SRIM runner is active. Run one at a time.' }
try {
    if ($TimeoutMinutes -lt 1 -or $TimeoutMinutes -gt 1440) { throw 'TimeoutMinutes must be 1..1440.' }
    $taskSrim = (Resolve-Path -LiteralPath $SrimDirectory).Path
    if (-not (Test-Path -LiteralPath (Join-Path $taskSrim 'TRIM.exe') -PathType Leaf)) { throw 'Select the installed SRIM folder containing TRIM.exe.' }
    if (-not (Test-Path -LiteralPath (Join-Path $taskSrim 'Data') -PathType Container)) { throw 'The SRIM Data folder is missing.' }
    $taskManifest = Get-Content -LiteralPath (Join-Path $taskRoot 'cases.json') -Raw -Encoding UTF8 | ConvertFrom-Json
    $taskCases = @($taskManifest.cases | Where-Object { $AllCases -or $_.required_remote })
    if ($CaseId.Count -gt 0) {
        $taskCases = @($taskManifest.cases | Where-Object { $CaseId -contains $_.id })
        foreach ($taskRequested in $CaseId) {
            if (@($taskCases | Where-Object { $_.id -eq $taskRequested }).Count -eq 0) { throw "Unknown case ID: $taskRequested" }
        }
    }
    if ($taskCases.Count -eq 0) { throw 'No selected cases.' }
    $taskStamp = Get-Date -Format 'yyyyMMdd-HHmmss-fff'
    $taskSession = Join-Path $taskRoot ('session-' + $taskStamp)
    $taskWorkRoot = Join-Path $taskSession 'work'
    $taskReturnRoot = Join-Path $taskSession 'RETURN_THIS_FOLDER'
    New-Item -ItemType Directory -Path $taskWorkRoot,$taskReturnRoot | Out-Null
    Copy-Item -LiteralPath (Join-Path $taskRoot 'cases.json') -Destination $taskReturnRoot
    $taskResults = @()
    $taskIndex = 0
    foreach ($taskCase in $taskCases) {
        $taskIndex++
        if (Test-Path -LiteralPath (Join-Path $taskRoot 'STOP_AFTER_CURRENT.txt')) {
            Write-Host 'STOP_AFTER_CURRENT.txt found. No next case will be started.'; break
        }
        Write-Host ("[{0}/{1}] {2}  ({3} incident ions)" -f $taskIndex,$taskCases.Count,$taskCase.name,$taskCase.ions)
        $taskRuntime = Join-Path $taskWorkRoot $taskCase.id
        $taskReturned = Join-Path $taskReturnRoot $taskCase.id
        New-Item -ItemType Directory -Path $taskRuntime,$taskReturned | Out-Null
        # Separate runtime copies: never write the user's installed SRIM files.
        # Do not copy old output/restore folders or the installer/media library.
        foreach ($taskFile in Get-ChildItem -LiteralPath $taskSrim -File) {
            if ($taskFile.Name -ieq 'SRIM-2013-Pro.exe' -or $taskFile.Extension -in '.pdf','.rtf','.gif','.png','.bmp','.jpg') { continue }
            Copy-Item -LiteralPath $taskFile.FullName -Destination $taskRuntime
        }
        Copy-Item -LiteralPath (Join-Path $taskSrim 'Data') -Destination (Join-Path $taskRuntime 'Data') -Recurse
        New-Item -ItemType Directory -Path (Join-Path $taskRuntime 'SRIM Outputs'),(Join-Path $taskRuntime 'SRIM Restore') | Out-Null
        Copy-Item -LiteralPath (Join-Path $taskRoot $taskCase.input_file) -Destination (Join-Path $taskRuntime 'TRIM.IN')
        [IO.File]::WriteAllBytes((Join-Path $taskRuntime 'TRIMAUTO'), [Text.Encoding]::ASCII.GetBytes("1`r`n`r`n"))
        $taskStarted = [DateTimeOffset]::Now
        $taskProc = Start-Process -FilePath (Join-Path $taskRuntime 'TRIM.exe') -WorkingDirectory $taskRuntime -WindowStyle Hidden -PassThru
        $taskOwnedProc = $taskProc
        $taskTimedOut = -not $taskProc.WaitForExit($TimeoutMinutes * 60000)
        if ($taskTimedOut) { Stop-Process -Id $taskProc.Id; $taskProc.WaitForExit() }
        $taskOwnedProc = $null
        # Return raw scientific files only, not SRIM executables or its Data folder.
        Copy-Item -LiteralPath (Join-Path $taskRuntime 'TRIM.IN'),(Join-Path $taskRuntime 'TRIMAUTO') -Destination $taskReturned
        foreach ($taskFile in Get-ChildItem -LiteralPath $taskRuntime -File) {
            if ($taskFile.Extension -ieq '.txt') { Copy-Item -LiteralPath $taskFile.FullName -Destination $taskReturned }
        }
        foreach ($taskSubdir in 'SRIM Outputs','SRIM Restore') {
            Copy-Item -LiteralPath (Join-Path $taskRuntime $taskSubdir) -Destination (Join-Path $taskReturned $taskSubdir) -Recurse
        }
        $taskActual = $null
        $taskTdata = Join-Path $taskReturned 'TDATA.txt'
        if (Test-Path -LiteralPath $taskTdata) {
            $taskText = Get-Content -LiteralPath $taskTdata -Raw
            if ($taskText -match 'Total Ions calculated\s*=\s*(\d+)') { $taskActual = [int]$Matches[1] }
        }
        $taskState = 'needs-review'
        if ($taskTimedOut) { $taskState = 'timeout-incomplete' }
        elseif ($taskActual -eq $taskCase.ions -and (Test-Path -LiteralPath (Join-Path $taskReturned 'SRIM Outputs\RANGE_3D.txt'))) { $taskState = 'completed-count-check' }
        $taskRecord = [ordered]@{ id=$taskCase.id; name=$taskCase.name; status=$taskState; requested_ions=$taskCase.ions; actual_ions=$taskActual; started=$taskStarted.ToString('o'); finished=[DateTimeOffset]::Now.ToString('o'); trim_exit_code=$taskProc.ExitCode; trim_exe_sha256=(Get-FileHash -LiteralPath (Join-Path $taskRuntime 'TRIM.exe') -Algorithm SHA256).Hash; input_sha256=(Get-FileHash -LiteralPath (Join-Path $taskReturned 'TRIM.IN') -Algorithm SHA256).Hash; note='Completion count is a transport-integrity check, not scientific validation.' }
        $taskRecord | ConvertTo-Json -Depth 12 | Set-Content -LiteralPath (Join-Path $taskReturned 'run-status.json') -Encoding UTF8
        $taskResults += $taskRecord
        @($taskResults) | ConvertTo-Json -Depth 12 | Set-Content -LiteralPath (Join-Path $taskReturnRoot 'run-summary.json') -Encoding UTF8
        Write-Host ("    {0}; actual ions = {1}" -f $taskState,$taskActual)
        if ($taskState -ne 'completed-count-check') { Write-Host 'Stopped after this incomplete case. Keep the raw output and send it back for inspection.'; break }
    }
    if (@($taskResults).Count -gt 0) {
        $taskZip = Join-Path $taskRoot ('SRIM_RESULTS-' + $taskStamp + '.zip')
        Compress-Archive -LiteralPath $taskReturnRoot -DestinationPath $taskZip
        Write-Host "Send this result ZIP back: $taskZip"
    }
    Write-Host 'The installed SRIM folder was not modified. Work files have been retained.'
}
finally {
    if ($null -ne $taskOwnedProc -and -not $taskOwnedProc.HasExited) {
        Stop-Process -Id $taskOwnedProc.Id -ErrorAction SilentlyContinue
    }
    $taskMutex.ReleaseMutex(); $taskMutex.Dispose()
}
