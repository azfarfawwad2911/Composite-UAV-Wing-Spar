# note: the input-file parameter must not be called $Input (PowerShell automatic variable); -Input still works as an alias
# Runs an MAPDL input for each row of a design list (columns: name + parameters); 1 core, below normal, one at a time.
param([string]$List, [Alias('Input')][string]$InFile, [string]$Work = (Join-Path $PSScriptRoot 'runs_lam'), [string]$Exe = 'C:\Program Files\ANSYS Inc\v261\ansys\bin\winx64\ANSYS261.exe')
New-Item -ItemType Directory -Force $Work | Out-Null
Copy-Item (Join-Path $PSScriptRoot $InFile) $Work -Force
foreach ($d in Import-Csv $List) {
  $f = "$Work\$($d.name)_out.txt"
  if ((Test-Path $f) -and (Select-String -Path $f -Pattern 'RUN COMPLETED' -SimpleMatch -Quiet)) { continue }   # a killed run leaves a partial out file: rerun it
  $a = @('-b', '-np', '1', '-dir', $Work, '-j', $d.name, '-i', "$Work\$InFile", '-o', "$Work\$($d.name)_out.txt")
  foreach ($pr in $d.PSObject.Properties) { if ($pr.Name -ne 'name') { $a += @("-$($pr.Name)", $pr.Value) } }
  $p = Start-Process -FilePath $Exe -ArgumentList $a -PassThru -WindowStyle Hidden
  try { $p.PriorityClass = 'BelowNormal' } catch {}
  $p.WaitForExit()
  "$(Get-Date -Format s) $($d.name) exit $($p.ExitCode)" | Add-Content "$Work\lam_progress.txt"
  # keep the disk free (R: filled up on 1-2 Dec): drop only scratch and restart files; the .rst result file is kept for every run
  Get-ChildItem $Work -File | Where-Object { $_.BaseName -eq $d.name -and $_.Extension -in '.esav', '.full', '.r001', '.rdb', '.mode', '.emat' } | Remove-Item -Force -ErrorAction SilentlyContinue
}




