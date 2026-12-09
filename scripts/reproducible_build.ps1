<#
.SYNOPSIS
    Build the release executable reproducibly and check that clean rebuilds match.

.DESCRIPTION
    Exports one commit with `git archive` into each work root, maps that root to a
    fixed drive letter with `subst`, and runs a clean
    `cargo build --release --locked --features <features>` there. With two or more
    work roots it builds them one after another and compares the SHA-256 of
    `ras-commander-fast-mesh.exe`. The exit code is 0 only when every hash is equal.

    What the script pins (see docs/reproducible-builds.md):
      * Fixed build root. The bundled HDF5 C build (hdf5-metno-src) compiles its
        install prefix, compiler flags and source paths into the library. The source
        export, CARGO_HOME and the target directory therefore live under one fixed
        drive letter, whatever the real path of the work root is.
      * --remap-path-prefix for the source, CARGO_HOME and target paths, so the Rust
        panic locations do not name the build drive either.
      * SOURCE_DATE_EPOCH from the commit time. CMake uses it for HDF5's
        "Configured on" date.
      * FAST_MESH_GIT_SHA set to the full commit SHA, as the release wheel does.
      * CARGO_INCREMENTAL=0.
    The repository's .cargo/config.toml adds /Brepro and /PDBALTPATH:%_PDB% for
    every Windows build, and .gitattributes pins the line endings of embedded files.

    Every build needs an empty or absent work root, so each build starts clean. The
    script never deletes a work root. -Clean runs `cargo clean` on the target
    directory after the hash is recorded; the exported source and the fresh
    CARGO_HOME remain for the caller to remove.

.PARAMETER WorkRoot
    One or more work roots, as an array or one comma-separated string (powershell -File
    passes a single string). Each must be absent or empty. Use roots whose paths have
    different lengths to show that the real path does not leak into the image.

.PARAMETER Source
    The git repository to export. Defaults to this script's repository.

.PARAMETER Commit
    The commit to build. Defaults to HEAD. Uncommitted changes are never built.

.PARAMETER Toolchain
    The rustup toolchain. Defaults to 1.100.0, the toolchain of the release wheel.

.PARAMETER Drive
    The fixed drive letter for the build root. It is part of the reproducible
    configuration: every build being compared must use the same letter.

.PARAMETER Receipt
    Optional path for a Markdown receipt (commit, toolchain, command, hashes).

.PARAMETER OutDir
    Optional directory to copy each built executable into, as <n>-<sha256>.exe.

.EXAMPLE
    powershell -NoProfile -ExecutionPolicy Bypass -File scripts\reproducible_build.ps1 `
        -WorkRoot "D:\repro\a,D:\repro\second-build" -Receipt D:\repro\receipt.md -Clean
#>
[CmdletBinding()]
param(
    [Parameter(Mandatory = $true)]
    [string[]]$WorkRoot,
    [string]$Source = (Split-Path -Parent $PSScriptRoot),
    [string]$Commit = 'HEAD',
    [string]$Features = 'hdf5',
    [string]$Toolchain = '1.100.0',
    [ValidatePattern('^[A-Za-z]$')]
    [string]$Drive = 'Q',
    [string]$Receipt,
    [string]$OutDir,
    [switch]$Clean
)

Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'

function Invoke-Checked {
    param([string]$Exe, [string[]]$Arguments)
    & $Exe @Arguments
    if ($LASTEXITCODE -ne 0) {
        throw "'$Exe $($Arguments -join ' ')' failed with exit code $LASTEXITCODE"
    }
}

function Get-FirstLine {
    param([string]$Exe, [string[]]$Arguments)
    try { $output = & $Exe @Arguments 2>&1 } catch { return '(unavailable)' }
    if ($LASTEXITCODE -ne 0) { return "(unavailable: exit $LASTEXITCODE)" }
    return (@($output) | Select-Object -First 1).ToString().Trim()
}

$Drive = $Drive.ToUpperInvariant()
$root = "${Drive}:"
$exeName = 'ras-commander-fast-mesh.exe'

# Resolve the commit and its time before anything changes.
$sha = (& git -C $Source rev-parse --verify "$Commit^{commit}").Trim()
if ($LASTEXITCODE -ne 0 -or $sha -notmatch '^[0-9a-f]{40}$') { throw "Cannot resolve commit '$Commit' in $Source" }
$epoch = (& git -C $Source log -1 --format=%ct $sha).Trim()
if ($LASTEXITCODE -ne 0 -or $epoch -notmatch '^\d+$') { throw "Cannot read the commit time of $sha" }

# The toolchain's own binaries; the build gets a fresh CARGO_HOME, so rustup proxies
# are not relied on.
$cargo = (& rustup which --toolchain $Toolchain cargo).Trim()
if ($LASTEXITCODE -ne 0) { throw "rustup toolchain $Toolchain is not installed" }
$rustc = (& rustup which --toolchain $Toolchain rustc).Trim()
if ($LASTEXITCODE -ne 0) { throw "rustup toolchain $Toolchain has no rustc" }

$tar = Join-Path $env:SystemRoot 'System32\tar.exe'
if (-not (Test-Path -LiteralPath $tar)) { $tar = 'tar' }

if ([IO.Directory]::Exists("$root\")) { throw "Drive $root is already in use; choose another -Drive for every build" }

# --remap-path-prefix values are TOML literal strings, so no quoting reaches the
# native command line. They merge with .cargo/config.toml's rustflags.
$remap = @(
    "'--remap-path-prefix=$root\src=/fast-mesh'",
    "'--remap-path-prefix=$root\cargo-home=/cargo'",
    "'--remap-path-prefix=$root\target=/target'"
) -join ','
$cargoArgs = @(
    'build', '--release', '--locked', '--features', $Features,
    '--config', "target.x86_64-pc-windows-msvc.rustflags=[$remap]"
)

$envNames = 'CARGO_HOME', 'CARGO_TARGET_DIR', 'CARGO_INCREMENTAL', 'SOURCE_DATE_EPOCH', 'FAST_MESH_GIT_SHA', 'RUSTC', 'RUSTFLAGS', 'CARGO_ENCODED_RUSTFLAGS', 'CARGO_BUILD_RUSTFLAGS'
$results = @()
$toolchainInfo = $null
$n = 0
# Resolve relative paths against the PowerShell location now, before the build
# changes it.
function Resolve-OutputPath([string]$Path) { $ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($Path) }
$WorkRoot = @($WorkRoot | ForEach-Object { $_ -split ',' } | ForEach-Object { $_.Trim() } | Where-Object { $_ } | ForEach-Object { Resolve-OutputPath $_ })
if ($WorkRoot.Count -eq 0) { throw 'No work root given' }
if ($OutDir) { $OutDir = Resolve-OutputPath $OutDir }
if ($Receipt) { $Receipt = Resolve-OutputPath $Receipt }

foreach ($work in $WorkRoot) {
    $n++
    if ([IO.Directory]::Exists($work) -and @(Get-ChildItem -LiteralPath $work -Force).Count -gt 0) {
        throw "Work root $work is not empty; every build must start clean"
    }
    [void][IO.Directory]::CreateDirectory($work)

    Write-Host "== build $n of $($WorkRoot.Count): $work as $root ($sha)"
    $archive = Join-Path $work 'src.tar'
    Invoke-Checked git @('-C', $Source, 'archive', '--format=tar', '--prefix=src/', '-o', $archive, $sha)
    Invoke-Checked $tar @('-xf', $archive, '-C', $work)
    Remove-Item -LiteralPath $archive

    $saved = @{}
    foreach ($name in $envNames) { $saved[$name] = [Environment]::GetEnvironmentVariable($name, 'Process') }
    $here = Get-Location
    Invoke-Checked subst @($root, $work)
    try {
        $env:CARGO_HOME = "$root\cargo-home"
        $env:CARGO_TARGET_DIR = "$root\target"
        $env:CARGO_INCREMENTAL = '0'
        $env:SOURCE_DATE_EPOCH = $epoch
        $env:FAST_MESH_GIT_SHA = $sha
        $env:RUSTC = $rustc
        foreach ($name in 'RUSTFLAGS', 'CARGO_ENCODED_RUSTFLAGS', 'CARGO_BUILD_RUSTFLAGS') {
            [Environment]::SetEnvironmentVariable($name, $null, 'Process')
        }
        # PowerShell may not see a drive letter created after it started.
        if (-not (Get-PSDrive -Name $Drive -PSProvider FileSystem -ErrorAction SilentlyContinue)) {
            [void](New-PSDrive -Name $Drive -PSProvider FileSystem -Root "$root\" -Scope Script)
        }
        # cargo reads .cargo/config.toml from the current directory.
        Set-Location -LiteralPath "$root\src"

        if ($null -eq $toolchainInfo) {
            $toolchainInfo = [ordered]@{
                rustc  = (& $rustc -vV) -join "`n"
                cargo  = Get-FirstLine $cargo @('-V')
                cmake  = Get-FirstLine 'cmake' @('--version')
                os     = [Environment]::OSVersion.VersionString
            }
        }

        $started = (Get-Date).ToUniversalTime()
        Invoke-Checked $cargo $cargoArgs
        $finished = (Get-Date).ToUniversalTime()

        $exe = "$root\target\release\$exeName"
        $hash = (Get-FileHash -LiteralPath $exe -Algorithm SHA256).Hash.ToLowerInvariant()
        $bytes = (Get-Item -LiteralPath $exe).Length
        if (-not $toolchainInfo.Contains('c_compiler')) {
            # CMake's compiler record exists for every generator (the Visual Studio
            # generators do not cache CMAKE_C_COMPILER).
            $record = Get-ChildItem -LiteralPath "$root\target\release\build" -Filter CMakeCCompiler.cmake -Recurse -ErrorAction SilentlyContinue | Select-Object -First 1
            $compiler = @()
            if ($record) {
                foreach ($key in 'CMAKE_C_COMPILER', 'CMAKE_C_COMPILER_VERSION', 'CMAKE_LINKER') {
                    $match = Select-String -LiteralPath $record.FullName -Pattern "^set\($key `"([^`"]*)`"\)" | Select-Object -First 1
                    if ($match) { $compiler += "$key=$($match.Matches[0].Groups[1].Value)" }
                }
            }
            $toolchainInfo['c_compiler'] = if ($compiler.Count) { $compiler -join '; ' } else { '(no CMake compiler record)' }
            # The linker's own banner gives its version.
            $linker = if ($record) { Select-String -LiteralPath $record.FullName -Pattern '^set\(CMAKE_LINKER "([^"]*)"\)' | Select-Object -First 1 } else { $null }
            $toolchainInfo['linker'] = '(unknown)'
            if ($linker) {
                try {
                    $banner = & $linker.Matches[0].Groups[1].Value 2>&1 | Where-Object { "$_" -match 'Version' } | Select-Object -First 1
                    if ($banner) { $toolchainInfo['linker'] = "$banner".Trim() }
                } catch { }
            }
            # The generator HDF5 was configured with (also recorded in its build settings).
            $cache = Get-ChildItem -LiteralPath "$root\target\release\build" -Filter CMakeCache.txt -Recurse -ErrorAction SilentlyContinue | Select-Object -First 1
            $generator = if ($cache) { Select-String -LiteralPath $cache.FullName -Pattern '^CMAKE_GENERATOR:INTERNAL=(.*)$' | Select-Object -First 1 } else { $null }
            $toolchainInfo['generator'] = if ($generator) { $generator.Matches[0].Groups[1].Value } else { '(no CMakeCache.txt)' }
        }
        if ($OutDir) {
            [void][IO.Directory]::CreateDirectory($OutDir)
            Copy-Item -LiteralPath $exe -Destination (Join-Path $OutDir "$n-$hash.exe")
        }
        if ($Clean) { Invoke-Checked $cargo @('clean', '--target-dir', "$root\target") }
        Write-Host "   SHA-256 $hash ($bytes bytes)"
        $results += [pscustomobject]@{ Build = $n; WorkRoot = $work; Started = $started; Finished = $finished; Bytes = $bytes; Sha256 = $hash }
    }
    finally {
        Set-Location -LiteralPath $here
        Remove-PSDrive -Name $Drive -Scope Script -ErrorAction SilentlyContinue
        & subst $root /D | Out-Null
        foreach ($name in $envNames) { [Environment]::SetEnvironmentVariable($name, $saved[$name], 'Process') }
    }
}

$distinct = @($results | Select-Object -ExpandProperty Sha256 -Unique)
$identical = $results.Count -lt 2 -or $distinct.Count -eq 1
$verdict = if ($results.Count -lt 2) { 'single build (nothing compared)' } elseif ($identical) { 'IDENTICAL' } else { 'DIFFERENT' }

$command = "cargo $($cargoArgs -join ' ')"
$lines = @(
    '# Reproducible release build receipt', '',
    "- Commit: ``$sha``",
    "- SOURCE_DATE_EPOCH: ``$epoch``",
    "- Features: ``$Features``",
    "- Build root: ``$root`` (subst); CARGO_HOME ``$root\cargo-home``, target ``$root\target``, source ``$root\src`` (git archive)",
    "- Command: ``$command``",
    "- Repository flags: .cargo/config.toml (``/Brepro``, ``/PDBALTPATH:%_PDB%``)",
    "- Environment: ``CARGO_INCREMENTAL=0``, ``FAST_MESH_GIT_SHA=$sha``",
    "- cargo: ``$($toolchainInfo.cargo)``",
    "- cmake: ``$($toolchainInfo.cmake)``; generator ``$($toolchainInfo.generator)``",
    "- C compiler: ``$($toolchainInfo.c_compiler)``",
    "- Linker: ``$($toolchainInfo.linker)``",
    "- OS: ``$($toolchainInfo.os)``",
    "- Verdict: **$verdict**", '',
    '| Build | Work root | Finished (UTC) | Bytes | SHA-256 |',
    '|---|---|---|---|---|'
)
foreach ($r in $results) {
    $lines += "| $($r.Build) | ``$($r.WorkRoot)`` | $($r.Finished.ToString('yyyy-MM-ddTHH:mm:ssZ')) | $($r.Bytes) | ``$($r.Sha256)`` |"
}
$lines += @('', '```text', $toolchainInfo.rustc, '```')
$text = ($lines -join "`n") + "`n"
Write-Host $text
if ($Receipt) {
    [void][IO.Directory]::CreateDirectory((Split-Path -Parent $Receipt))
    [IO.File]::WriteAllText($Receipt, $text, (New-Object Text.UTF8Encoding $false))
}
if (-not $identical) { exit 1 }
exit 0
