# -*- mode: python ; coding: utf-8 -*-


a = Analysis(
    ['dsides_app.py'],
    pathex=[],
    binaries=[],
    datas=[],
    hiddenimports=['adremo', 'alpctl', 'alpdat', 'alplim', 'alpmod', 'alputl', 'codp', 'coeff2', 'conacc', 'conchk', 'concor', 'conlin', 'conver', 'deriv', 'devcal', 'dfcalc', 'dsides_app', 'expctl', 'foragemv', 'foragept', 'gcalc', 'hjmain', 'initab', 'initsl', 'mlinop', 'mplex', 'parcmp', 'press', 'prmult', 'prppcf', 'prppif', 'prtalp', 'selcal', 'selctl', 'selcyc', 'seldat', 'selhlo', 'selmer', 'selprt', 'selsen', 'suntim', 'test', 'updtab', 'xplore'],
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=[],
    noarchive=False,
    optimize=0,
)
pyz = PYZ(a.pure)

exe = EXE(
    pyz,
    a.scripts,
    a.binaries,
    a.datas,
    [],
    name='DSIDES',
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=True,
    upx_exclude=[],
    runtime_tmpdir=None,
    console=True,
    disable_windowed_traceback=False,
    argv_emulation=False,
    target_arch=None,
    codesign_identity=None,
    entitlements_file=None,
)
