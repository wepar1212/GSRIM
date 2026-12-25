# Accessibility-only bridge to the native GSRIM window.
#
# Reads and writes Qt widgets through Windows UI Automation (UIA). It never
# calls SetCursorPos/mouse_event/SendKeys, so the mouse cursor and keyboard
# focus are untouched. All localizable UI strings arrive as UTF-8 JSON from the
# caller, keeping this file ASCII-only for Windows PowerShell 5.1.
param([Parameter(Mandatory = $true)][string]$Json)

$ErrorActionPreference = 'Stop'
[Console]::OutputEncoding = [System.Text.UTF8Encoding]::new($false)

Add-Type -AssemblyName UIAutomationClient
Add-Type -AssemblyName UIAutomationTypes
Add-Type -AssemblyName System.Drawing
Add-Type @"
using System;
using System.Runtime.InteropServices;
public class GsUiaWin32 {
  [DllImport("user32.dll")] public static extern bool GetWindowRect(IntPtr hWnd, out RECT rect);
  [DllImport("user32.dll")] public static extern bool PrintWindow(IntPtr hWnd, IntPtr hdc, uint flags);
  [DllImport("user32.dll")] public static extern bool IsIconic(IntPtr hWnd);
  [DllImport("user32.dll")] public static extern bool ShowWindow(IntPtr hWnd, int nCmdShow);
  [DllImport("user32.dll")] public static extern bool SetProcessDPIAware();
  public delegate bool EnumWindowsProc(IntPtr hWnd, IntPtr lParam);
  [DllImport("user32.dll")] public static extern bool EnumWindows(EnumWindowsProc lpEnumFunc, IntPtr lParam);
  [DllImport("user32.dll")] public static extern uint GetWindowThreadProcessId(IntPtr hWnd, out uint lpdwProcessId);
  [DllImport("user32.dll")] public static extern bool IsWindowVisible(IntPtr hWnd);
  public static IntPtr[] VisibleWindowsOf(int pid) {
    var list = new System.Collections.Generic.List<IntPtr>();
    EnumWindows((h, l) => {
      uint owner; GetWindowThreadProcessId(h, out owner);
      if (owner == (uint)pid && IsWindowVisible(h)) { list.Add(h); }
      return true;
    }, IntPtr.Zero);
    return list.ToArray();
  }
  public struct RECT { public int Left; public int Top; public int Right; public int Bottom; }
}
"@

# Match the Qt window's physical pixels so GetWindowRect and PrintWindow agree
# on high-DPI displays (the window is otherwise captured clipped).
[GsUiaWin32]::SetProcessDPIAware() | Out-Null

$request = $Json | ConvertFrom-Json

$labels = @{}
foreach ($property in $request.labels.PSObject.Properties) {
    $labels[$property.Name] = @($property.Value)
}
$terminalPattern = [string]$request.status_terminal

function Get-GsProcess {
    $candidates = @(Get-Process | Where-Object { $_.MainWindowTitle -like 'GSRIM*' -and $_.MainWindowHandle -ne 0 })
    if ($candidates.Count -eq 0) { return $null }
    # The desktop window is titled exactly "GSRIM" or "GSRIM · ..."; unrelated
    # applications whose title merely begins with GSRIM are not the target.
    $desktop = @($candidates | Where-Object { $_.MainWindowTitle -match '^GSRIM(\s|·|－|$)' })
    if ($desktop.Count -gt 0) { return $desktop | Select-Object -First 1 }
    return $candidates | Select-Object -First 1
}

function Get-GsWindow([int]$processId) {
    $condition = New-Object System.Windows.Automation.PropertyCondition(
        [System.Windows.Automation.AutomationElement]::ProcessIdProperty, $processId)
    [System.Windows.Automation.AutomationElement]::RootElement.FindFirst(
        [System.Windows.Automation.TreeScope]::Children, $condition)
}

function Get-All($window) {
    $window.FindAll([System.Windows.Automation.TreeScope]::Descendants,
        [System.Windows.Automation.Condition]::TrueCondition)
}

function Get-Value($element) {
    try {
        $pattern = $element.GetCurrentPattern([System.Windows.Automation.ValuePattern]::Pattern)
        return $pattern.Current.Value
    } catch {
        return $element.Current.Name
    }
}

function Get-IonPair($all) {
    $combos = @($all | Where-Object { $_.Current.ControlType.ProgrammaticName -eq 'ControlType.ComboBox' })
    foreach ($combo in $combos) {
        $children = $combo.FindAll([System.Windows.Automation.TreeScope]::Descendants,
            [System.Windows.Automation.Condition]::TrueCondition)
        $edit = $children | Where-Object { $_.Current.ControlType.ProgrammaticName -eq 'ControlType.Edit' } |
            Select-Object -First 1
        if ($edit) { return [pscustomobject]@{ Combo = $combo; Edit = $edit } }
    }
    return $null
}

function Find-EditByLabel($all, [string]$key) {
    $wanted = @($labels[$key])
    if ($wanted.Count -eq 0) { return $null }
    $texts = @($all | Where-Object { $_.Current.ControlType.ProgrammaticName -eq 'ControlType.Text' })
    $edits = @($all | Where-Object { $_.Current.ControlType.ProgrammaticName -eq 'ControlType.Edit' })
    foreach ($label in $wanted) {
        if (-not $label) { continue }
        foreach ($text in $texts) {
            $name = $text.Current.Name
            if ($name -ne $label -and -not $name.StartsWith($label)) { continue }
            $labelRect = $text.Current.BoundingRectangle
            $best = $null
            $bestDy = 1e9
            foreach ($edit in $edits) {
                $rect = $edit.Current.BoundingRectangle
                $dy = $rect.Top - $labelRect.Top
                $dx = $rect.Left - $labelRect.Left
                if ($dy -ge -4 -and $dy -le 80 -and $dx -ge -20 -and $dx -le 110 -and $dy -lt $bestDy) {
                    $best = $edit
                    $bestDy = $dy
                }
            }
            if ($best) { return $best }
        }
    }
    return $null
}

function Ensure-Visible {
    $process = Get-GsProcess
    if (-not $process) { throw 'GSRIM window is not open' }
    $handle = $process.MainWindowHandle
    if ([GsUiaWin32]::IsIconic($handle)) {
        # SW_SHOWNOACTIVATE: restore without taking keyboard focus from the user.
        [GsUiaWin32]::ShowWindow($handle, 4) | Out-Null
        Start-Sleep -Milliseconds 600
    }
    return $process
}

function Get-ProcessWindows([int]$processId) {
    $windows = @()
    foreach ($handle in [GsUiaWin32]::VisibleWindowsOf($processId)) {
        try {
            $element = [System.Windows.Automation.AutomationElement]::FromHandle([IntPtr]$handle)
            if ($element) { $windows += $element }
        } catch { }
    }
    return $windows
}

function Wait-Dialog([int]$processId, [IntPtr]$mainHandle, [double]$seconds) {
    $deadline = (Get-Date).AddSeconds($seconds)
    do {
        Start-Sleep -Milliseconds 250
        foreach ($window in Get-ProcessWindows $processId) {
            if ($window.Current.NativeWindowHandle -ne $mainHandle.ToInt64()) { return $window }
        }
    } while ((Get-Date) -lt $deadline)
    return $null
}

function Wait-NoDialog([int]$processId, [IntPtr]$mainHandle, [double]$seconds) {
    $deadline = (Get-Date).AddSeconds($seconds)
    do {
        $other = $null
        foreach ($window in Get-ProcessWindows $processId) {
            if ($window.Current.NativeWindowHandle -ne $mainHandle.ToInt64()) { $other = $window; break }
        }
        if (-not $other) { return $true }
        Start-Sleep -Milliseconds 250
    } while ((Get-Date) -lt $deadline)
    return $false
}

function Get-DialogFilenameEdit($dialog) {
    $edits = @($dialog.FindAll([System.Windows.Automation.TreeScope]::Descendants,
            [System.Windows.Automation.Condition]::TrueCondition) |
        Where-Object { $_.Current.ControlType.ProgrammaticName -eq 'ControlType.Edit' })
    if ($edits.Count -eq 0) { return $null }
    return $edits | Sort-Object { $_.Current.BoundingRectangle.Top } | Select-Object -Last 1
}

function Invoke-DialogButton($dialog, [string]$pattern) {
    $buttons = @($dialog.FindAll([System.Windows.Automation.TreeScope]::Descendants,
            [System.Windows.Automation.Condition]::TrueCondition) |
        Where-Object { $_.Current.ControlType.ProgrammaticName -eq 'ControlType.Button' })
    $button = $buttons | Where-Object { $_.Current.Name -match $pattern } | Select-Object -First 1
    if (-not $button) {
        $names = ($buttons | ForEach-Object { $_.Current.Name }) -join ', '
        throw "dialog button '$pattern' not found (buttons: $names)"
    }
    $invoke = $button.GetCurrentPattern([System.Windows.Automation.InvokePattern]::Pattern)
    $invoke.Invoke()
}

function Select-Element($element) {
    $selection = $element.GetCurrentPattern([System.Windows.Automation.SelectionItemPattern]::Pattern)
    $selection.Select()
}

function Get-StatusText($all, $windowRect) {
    $bottom = $windowRect.Top + $windowRect.Height - 130
    $items = @($all | Where-Object {
        $_.Current.ControlType.ProgrammaticName -eq 'ControlType.Text' -and
        $_.Current.BoundingRectangle.Top -ge $bottom -and
        $_.Current.BoundingRectangle.Left -lt ($windowRect.Left + 430) -and
        $_.Current.Name -ne ''
    } | Sort-Object { $_.Current.BoundingRectangle.Top })
    if ($items.Count -gt 0) { return $items[0].Current.Name }
    return ''
}

function Get-SelectedTab($all) {
    $tabs = @($all | Where-Object { $_.Current.ControlType.ProgrammaticName -eq 'ControlType.TabItem' })
    foreach ($tab in $tabs) {
        try {
            $selection = $tab.GetCurrentPattern([System.Windows.Automation.SelectionItemPattern]::Pattern)
            if ($selection.Current.IsSelected) { return $tab.Current.Name }
        } catch { }
    }
    return ''
}

function Get-Progress($all) {
    $bar = $all | Where-Object { $_.Current.ControlType.ProgrammaticName -eq 'ControlType.ProgressBar' } |
        Select-Object -First 1
    if (-not $bar) { return $null }
    try {
        $range = $bar.GetCurrentPattern([System.Windows.Automation.RangeValuePattern]::Pattern)
        return [pscustomobject]@{ Value = [double]$range.Current.Value; Maximum = [double]$range.Current.Maximum }
    } catch {
        return $null
    }
}

function Read-State {
    $process = Get-GsProcess
    if (-not $process) { return [ordered]@{ ok = $true; window = $false; running = $false } }
    $window = Get-GsWindow $process.Id
    if (-not $window) { return [ordered]@{ ok = $true; window = $false; running = $false } }
    $all = Get-All $window
    $windowRect = $window.Current.BoundingRectangle
    $state = [ordered]@{
        ok      = $true
        window  = $true
        running = $true
        pid     = $process.Id
        title   = $process.MainWindowTitle
    }
    $ion = Get-IonPair $all
    if ($ion) { $state['ion'] = Get-Value $ion.Edit }
    foreach ($key in @('z', 'mass', 'energy_kev', 'angle_deg', 'name', 'ions', 'seed', 'batch_size',
            'bins', 'cutoff_ev', 'max_events', 'impact_scale')) {
        $edit = Find-EditByLabel $all $key
        if ($edit) { $state[$key] = Get-Value $edit }
    }
    $state['status'] = Get-StatusText $all $windowRect
    $state['tab'] = Get-SelectedTab $all
    $progress = Get-Progress $all
    if ($progress) {
        $state['progress'] = [ordered]@{ value = $progress.Value; maximum = $progress.Maximum }
    }
    return $state
}

function Set-Field([string]$key, [string]$value) {
    $process = Get-GsProcess
    if (-not $process) { throw 'GSRIM window is not open' }
    $window = Get-GsWindow $process.Id
    $all = Get-All $window
    if ($key -eq 'ion') {
        $pair = Get-IonPair $all
        if (-not $pair) { throw 'ion element field not found' }
        $target = $pair.Edit
    } else {
        $target = Find-EditByLabel $all $key
        if (-not $target) { throw "field '$key' not found in the GSRIM window" }
    }
    $pattern = $target.GetCurrentPattern([System.Windows.Automation.ValuePattern]::Pattern)
    if ($pattern.Current.IsReadOnly) { throw "field '$key' is read-only" }
    $pattern.SetValue($value)
}

function Save-Screenshot([string]$path) {
    $process = Ensure-Visible
    $rect = New-Object GsUiaWin32+RECT
    [GsUiaWin32]::GetWindowRect($process.MainWindowHandle, [ref]$rect) | Out-Null
    $width = $rect.Right - $rect.Left
    $height = $rect.Bottom - $rect.Top
    if ($width -le 0 -or $height -le 0) { throw 'invalid window rectangle' }
    $bitmap = New-Object System.Drawing.Bitmap($width, $height)
    $graphics = [System.Drawing.Graphics]::FromImage($bitmap)
    $hdc = $graphics.GetHdc()
    $printed = [GsUiaWin32]::PrintWindow($process.MainWindowHandle, $hdc, 2)
    $graphics.ReleaseHdc($hdc)
    $graphics.Dispose()
    $bitmap.Save($path, [System.Drawing.Imaging.ImageFormat]::Png)
    $bitmap.Dispose()
    return [ordered]@{
        ok          = $true
        path        = $path
        width       = $width
        height      = $height
        bytes       = (Get-Item $path).Length
        printwindow = [bool]$printed
    }
}

try {
    switch ($request.command) {
        'state' {
            $result = Read-State
        }
        'open' {
            $process = Get-GsProcess
            if (-not $process) {
                Start-Process -FilePath $request.python -ArgumentList '-m', 'gsrim.desktop' `
                    -WorkingDirectory $request.root | Out-Null
                $waitSeconds = 30.0
                if ($request.wait_s) { $waitSeconds = [double]$request.wait_s }
                $deadline = (Get-Date).AddSeconds($waitSeconds)
                do {
                    Start-Sleep -Milliseconds 400
                    $process = Get-GsProcess
                } while (-not $process -and (Get-Date) -lt $deadline)
                if (-not $process) { throw 'GSRIM window did not appear in time' }
            }
            Start-Sleep -Milliseconds 600
            Ensure-Visible | Out-Null
            $result = Read-State
        }
        'set' {
            $before = Read-State
            foreach ($property in $request.fields.PSObject.Properties) {
                Set-Field $property.Name ([string]$property.Value)
                Start-Sleep -Milliseconds 150
            }
            Start-Sleep -Milliseconds 250
            $after = Read-State
            $result = [ordered]@{ ok = $true; before = $before; after = $after }
        }
        'run' {
            $process = Get-GsProcess
            if (-not $process) { throw 'GSRIM window is not open' }
            $window = Get-GsWindow $process.Id
            $all = Get-All $window
            $button = $all | Where-Object {
                $_.Current.ControlType.ProgrammaticName -eq 'ControlType.Button' -and
                ($_.Current.AutomationId -like '*.start' -or $_.Current.Name -eq 'Save input & run' -or
                    $_.Current.AutomationId -eq 'QApplication.MainWindow.QWidget.QTabWidget.qt_tabwidget_stackedwidget.QScrollArea.qt_scrollarea_viewport.QWidget.start')
            } | Select-Object -First 1
            if (-not $button) { throw 'start button not found' }
            $invoke = $button.GetCurrentPattern([System.Windows.Automation.InvokePattern]::Pattern)
            $started = Get-Date
            $invoke.Invoke()
            $waitSeconds = 60.0
            if ($request.wait_s) { $waitSeconds = [double]$request.wait_s }
            $deadline = $started.AddSeconds($waitSeconds)
            $state = $null
            $finished = $false
            while ((Get-Date) -lt $deadline) {
                Start-Sleep -Milliseconds 400
                $dialog = Wait-Dialog $process.Id $process.MainWindowHandle 0.2
                if ($dialog) {
                    $buttons = @($dialog.FindAll([System.Windows.Automation.TreeScope]::Descendants,
                            [System.Windows.Automation.Condition]::TrueCondition) |
                        Where-Object { $_.Current.ControlType.ProgrammaticName -eq 'ControlType.Button' })
                    $yes = $buttons | Where-Object { $_.Current.Name -match '^(是|Yes|确定|OK)' } |
                        Select-Object -First 1
                    if ($yes) {
                        $confirm = $yes.GetCurrentPattern([System.Windows.Automation.InvokePattern]::Pattern)
                        $confirm.Invoke()
                        Start-Sleep -Milliseconds 500
                    }
                }
                $state = Read-State
                if (-not $state.window) { throw 'GSRIM window closed during the run' }
                $status = [string]$state.status
                $terminal = $false
                if ($terminalPattern -and $status -match $terminalPattern) { $terminal = $true }
                $progressDone = $false
                if ($state.Contains('progress')) {
                    $progressDone = ([double]$state.progress.maximum -gt 0) -and
                        ([double]$state.progress.value -ge [double]$state.progress.maximum)
                }
                if ($terminal -and $progressDone) {
                    $finished = $true
                    break
                }
                if ($status -match 'Failed|Stopped|Paused|diagnostic') {
                    $finished = $true
                    break
                }
            }
            $result = [ordered]@{
                ok       = $true
                finished = $finished
                elapsed  = [math]::Round(((Get-Date) - $started).TotalSeconds, 2)
                state    = $state
            }
        }
        'open_project' {
            $process = Ensure-Visible
            $window = Get-GsWindow $process.Id
            $all = Get-All $window
            $button = $all | Where-Object {
                $_.Current.ControlType.ProgrammaticName -eq 'ControlType.Button' -and
                $_.Current.Name -match '打开项目|Open project'
            } | Select-Object -First 1
            if (-not $button) { throw 'Open project button not found' }
            $invoke = $button.GetCurrentPattern([System.Windows.Automation.InvokePattern]::Pattern)
            $invoke.Invoke()
            $dialog = Wait-Dialog $process.Id $process.MainWindowHandle 10
            if (-not $dialog) { throw 'Open dialog did not appear' }
            Start-Sleep -Milliseconds 400
            $edit = Get-DialogFilenameEdit $dialog
            if (-not $edit) { throw 'file name field not found in the open dialog' }
            $value = $edit.GetCurrentPattern([System.Windows.Automation.ValuePattern]::Pattern)
            $value.SetValue($request.path)
            Start-Sleep -Milliseconds 300
            Invoke-DialogButton $dialog '打开|Open'
            if (-not (Wait-NoDialog $process.Id $process.MainWindowHandle 10)) {
                $remaining = Wait-Dialog $process.Id $process.MainWindowHandle 1
                $detail = ''
                if ($remaining) {
                    $texts = @($remaining.FindAll([System.Windows.Automation.TreeScope]::Descendants,
                            [System.Windows.Automation.Condition]::TrueCondition) |
                        Where-Object { $_.Current.ControlType.ProgrammaticName -eq 'ControlType.Text' } |
                        ForEach-Object { $_.Current.Name })
                    $detail = ($texts -join ' | ')
                }
                throw "open project did not complete: $detail"
            }
            Start-Sleep -Milliseconds 700
            $result = [ordered]@{ ok = $true; path = $request.path; state = (Read-State) }
        }
        'save_chart' {
            $process = Ensure-Visible
            $window = Get-GsWindow $process.Id
            $all = Get-All $window
            $tab = $all | Where-Object {
                $_.Current.ControlType.ProgrammaticName -eq 'ControlType.TabItem' -and
                $_.Current.Name -match '结果|Result'
            } | Select-Object -First 1
            if ($tab) { Select-Element $tab; Start-Sleep -Milliseconds 400 }
            $all = Get-All $window
            $item = $all | Where-Object {
                $_.Current.ControlType.ProgrammaticName -eq 'ControlType.ListItem' -and
                $_.Current.Name -match '离子与反冲|Ion and recoil'
            } | Select-Object -First 1
            if ($item) { Select-Element $item; Start-Sleep -Milliseconds 500 }
            $all = Get-All $window
            $check = $all | Where-Object {
                $_.Current.ControlType.ProgrammaticName -eq 'ControlType.CheckBox' -and
                $_.Current.Name -match '显示靶原子|Show target'
            } | Select-Object -First 1
            if ($check) {
                $toggle = $check.GetCurrentPattern([System.Windows.Automation.TogglePattern]::Pattern)
                if ($toggle.Current.ToggleState.ToString() -ne 'Off') {
                    $toggle.Toggle()
                    Start-Sleep -Milliseconds 300
                }
            }
            $all = Get-All $window
            $button = $all | Where-Object {
                $_.Current.ControlType.ProgrammaticName -eq 'ControlType.Button' -and
                $_.Current.Name -match '保存图表|Save chart'
            } | Select-Object -First 1
            if (-not $button) { throw 'Save chart button not found' }
            if (-not $button.Current.IsEnabled) { throw 'Save chart is disabled; run a calculation first' }
            $invoke = $button.GetCurrentPattern([System.Windows.Automation.InvokePattern]::Pattern)
            $invoke.Invoke()
            $dialog = Wait-Dialog $process.Id $process.MainWindowHandle 10
            if (-not $dialog) { throw 'Save chart dialog did not appear' }
            Start-Sleep -Milliseconds 400
            $edit = Get-DialogFilenameEdit $dialog
            if (-not $edit) { throw 'file name field not found in the save dialog' }
            $value = $edit.GetCurrentPattern([System.Windows.Automation.ValuePattern]::Pattern)
            $value.SetValue($request.path)
            Start-Sleep -Milliseconds 300
            Invoke-DialogButton $dialog '保存|Save'
            $closed = Wait-NoDialog $process.Id $process.MainWindowHandle 10
            Start-Sleep -Milliseconds 500
            if (-not (Test-Path -LiteralPath $request.path)) {
                throw "chart file was not written: $($request.path) (dialog closed: $closed)"
            }
            $result = [ordered]@{
                ok    = $true
                path  = $request.path
                bytes = (Get-Item -LiteralPath $request.path).Length
                state = (Read-State)
            }
        }
        'capture' {
            $result = Save-Screenshot $request.path
        }
        default {
            throw "unknown bridge command: $($request.command)"
        }
    }
    $result | ConvertTo-Json -Compress -Depth 8
} catch {
    @{ ok = $false; error = $_.Exception.Message } | ConvertTo-Json -Compress
}
