{ Free Pascal/Lazarus binding to the thebes C API (thebes_c.h), loaded at run time with DynLibs. LongInt is int32_t. }
unit thebes_api;

{$mode objfpc}{$H+}

interface

uses
  DynLibs, SysUtils;

const
{$ifdef Windows}
  ThebesLibraryName = 'thebes.' + SharedSuffix;
{$else}
  ThebesLibraryName = 'libthebes.' + SharedSuffix;
{$endif}

  // Version of the C header this unit follows; LoadThebes refuses a library with another binary interface
  THEBES_VERSION_MAJOR = 1;
  THEBES_VERSION_MINOR = 0;
  THEBES_VERSION_PATCH = 0;
  ThebesAbiVersion = 1; // THEBES_ABI_VERSION of thebes_c.h (the function thebes_abi_version takes that name in Pascal)

  // Largest nmax and nquad accepted
  THEBES_MAX_NMAX = 400;
  THEBES_MAX_NQUAD = 20000;

  // Error codes
  THEBES_OK = 0;
  THEBES_E_ARGUMENT = -1;
  THEBES_E_BUFFER = -2;
  THEBES_E_STATE = -3;
  THEBES_E_COMPUTE = -4;
  THEBES_E_INTERNAL = -5;

  // Algorithms
  THEBES_ALGO_AUTO = 0;
  THEBES_ALGO_SPHEROID = 1;
  THEBES_ALGO_GENERIC = 2;

  // Materials
  THEBES_MAT_AU = 0;
  THEBES_MAT_AG = 1;
  THEBES_MAT_SI = 2;

  // Efficiencies, albedo and cross-sections in arrays q[THEBES_NQ]
  THEBES_QEXT = 0;
  THEBES_QSCA = 1;
  THEBES_QABS = 2;
  THEBES_ALBEDO = 3;
  THEBES_CEXT = 4;
  THEBES_CSCA = 5;
  THEBES_CABS = 6;
  THEBES_NQ = 7;

  // Surface averages in arrays out[THEBES_NFIELD]
  THEBES_E2 = 0;
  THEBES_E2PERP = 1;
  THEBES_E2PAR = 2;
  THEBES_EABS = 3;
  THEBES_E4 = 4;
  THEBES_NFIELD = 5;

  // Column blocks of thebes_spectrum rows
  THEBES_SPEC_OA = 0;
  THEBES_SPEC_FIXED = THEBES_NQ;
  THEBES_SPEC_FIELD = 2*THEBES_NQ;
  THEBES_SPEC_NCOLS = 2*THEBES_NQ + THEBES_NFIELD;

  // Columns of thebes_scattering_matrix rows: theta (deg), F11, F22, F33, F44, F12, F34
  THEBES_SM_NCOLS = 7;

  // Columns of thebes_spectrum_oriented rows
  THEBES_ORIENT_CEXT = 0;
  THEBES_ORIENT_CSCA = 1;
  THEBES_ORIENT_CABS = 2;
  THEBES_ORIENT_CEXT_OA = 3;
  THEBES_ORIENT_CSCA_OA = 4;
  THEBES_ORIENT_CABS_OA = 5;
  THEBES_ORIENT_NCOLS = 6;

  // Values written by thebes_tmatrix_oriented: Cext, Csca, Cabs, then K0..K3 for each
  THEBES_OR_CEXT = 0;
  THEBES_OR_CSCA = 1;
  THEBES_OR_CABS = 2;
  THEBES_OR_KEXT = 3;
  THEBES_OR_KSCA = 7;
  THEBES_OR_KABS = 11;
  THEBES_OR_NVALUES = 15;

{$PACKRECORDS C}

type
  PThebesShape = type Pointer;
  PPThebesShape = ^PThebesShape;
  PThebesTMatrix = type Pointer;
  PPThebesTMatrix = ^PThebesTMatrix;

  // Fill with thebes_options_default first: it sets size, which lets later versions add fields
  TThebesOptions = record
    size: LongInt;        // SizeOf(TThebesOptions), set by thebes_options_default
    get_r: LongInt;       // nonzero: also compute R (required for internal coefficients and surface fields)
    delta: LongInt;       // extra multipoles nq = nmax + delta; negative: estimate
    nb: LongInt;          // orders for Bessel products; <= 0: estimate
    symmetric_t: LongInt; // nonzero: symmetrize T
    algorithm: LongInt;   // THEBES_ALGO_*
  end;
  PThebesOptions = ^TThebesOptions;

  // Axis relative to the beam (lab z): beta from the beam, alpha azimuth from x, spread of the axis; radians.
  // Fill with thebes_orientation_default first
  TThebesOrientation = record
    size: LongInt;    // SizeOf(TThebesOrientation), set by thebes_orientation_default
    beta: Double;
    alpha: Double;
    spread: Double;   // von Mises-Fisher width, kappa = 1/spread^2; 0: aligned
    n_gamma: LongInt; // <= 0: 16
    n_psi: LongInt;   // <= 0: 24
  end;
  PThebesOrientation = ^TThebesOrientation;

  // Plane wave in the lab frame, as in scattnlay: travels along +z with E = cos(psi) x + sin(psi) y; particle axis at beta from
  // the beam and azimuth alpha from x; radians. A nil pointer is beta = alpha = psi = 0 (wave along the axis, E along x).
  // Fill with thebes_incidence_default first (or set size to SizeOf(TThebesIncidence))
  TThebesIncidence = record
    size: LongInt;    // SizeOf(TThebesIncidence), set by thebes_incidence_default
    beta: Double;
    alpha: Double;
    psi: Double;
  end;
  PThebesIncidence = ^TThebesIncidence;

  TThebesLogFn = procedure(message: PChar; user: Pointer); cdecl;

// The records must have the layout of the C structures
{$if SizeOf(TThebesOptions) <> 24}{$error TThebesOptions does not match thebes_options}{$endif}
{$if SizeOf(TThebesOrientation) <> 40}{$error TThebesOrientation does not match thebes_orientation}{$endif}
{$if SizeOf(TThebesIncidence) <> 32}{$error TThebesIncidence does not match thebes_incidence}{$endif}

type

  EThebesError = class(Exception)
  public
    Code: LongInt;
  end;

var
  thebes_version: function: PChar; cdecl;
  thebes_abi_version: function: LongInt; cdecl;
  thebes_last_error: function: PChar; cdecl;
  thebes_set_log: procedure(fn: TThebesLogFn; user: Pointer); cdecl;
  thebes_set_num_threads: procedure(n: LongInt); cdecl;
  thebes_options_default: procedure(opts: PThebesOptions); cdecl;
  thebes_incidence_default: procedure(inc: PThebesIncidence); cdecl;
  thebes_orientation_default: procedure(orient: PThebesOrientation); cdecl;

  // Spheroid of transverse diameter and length along the axis (length > diameter: prolate), or from the volume-equivalent radius
  // and the aspect ratio length/diameter
  thebes_spheroid_new: function(diameter, length: Double; out_: PPThebesShape): LongInt; cdecl;
  thebes_spheroid_new_rev: function(r_v, aspect: Double; out_: PPThebesShape): LongInt; cdecl;
  // Nanorod of diameter, total length and cap height (0: flat, diameter/2: hemispheres), or from the volume-equivalent radius,
  // the aspect ratio length/diameter and the cap aspect ratio cap_height/radius
  thebes_nanorod_new: function(diameter, length, cap_height: Double; out_: PPThebesShape): LongInt; cdecl;
  thebes_nanorod_new_rev: function(r_v, aspect, cap_aspect: Double; out_: PPThebesShape): LongInt; cdecl;
  thebes_shape_free: procedure(shape: PThebesShape); cdecl;
  thebes_shape_info: function(shape: PThebesShape; volume, surface, r_min, r_max, r_v: PDouble): LongInt; cdecl;
  thebes_shape_r: function(shape: PThebesShape; n: LongInt; theta, r, drdt: PDouble): LongInt; cdecl;

  thebes_tmatrix_new: function(shape: PThebesShape; k, m_re, m_im: Double; nmax, nquad: LongInt; opts: PThebesOptions;
    out_: PPThebesTMatrix): LongInt; cdecl;
  thebes_estimate_nmax_nquad: function(shape: PThebesShape; k, m_re, m_im: Double; opts: PThebesOptions; accuracy: Double;
    nmax, nquad: PLongInt): LongInt; cdecl;
  thebes_tmatrix_free: procedure(t: PThebesTMatrix); cdecl;
  thebes_tmatrix_info: function(t: PThebesTMatrix; nmax, delta, nq, nb, has_r: PLongInt): LongInt; cdecl;
  thebes_tmatrix_oa: function(t: PThebesTMatrix; q: PDouble): LongInt; cdecl;
  thebes_tmatrix_block: function(t: PThebesTMatrix; m, which: LongInt; buf: PDouble; capacity: LongInt; dim: PLongInt): LongInt; cdecl;
  thebes_fixed: function(t: PThebesTMatrix; inc: PThebesIncidence; q: PDouble): LongInt; cdecl;
  thebes_coefficients: function(t: PThebesTMatrix; inc: PThebesIncidence; capacity: LongInt; anm, bnm, cnm, dnm: PDouble;
    count: PLongInt): LongInt; cdecl;
  thebes_surface_field: function(t: PThebesTMatrix; inc: PThebesIncidence; nquad_field: LongInt; out_: PDouble): LongInt; cdecl;
  thebes_scattering_matrix: function(t: PThebesTMatrix; n_theta: LongInt; out_, g: PDouble): LongInt; cdecl;
  thebes_spectrum: function(shape: PThebesShape; n_lambda: LongInt; lambda, n: PDouble; n_host: Double; nmax, nquad: LongInt;
    opts: PThebesOptions; inc: PThebesIncidence; nquad_field: LongInt; out_: PDouble): LongInt; cdecl;
  thebes_eps: function(material, n: LongInt; lambda, eps: PDouble): LongInt; cdecl;
  thebes_index: function(material, n: LongInt; lambda, index: PDouble): LongInt; cdecl;
  // stokes points to (I, Q, U, V) with V = -2 Im(Ex Ey*)
  thebes_chebyshev_new: function(r0, eps: Double; n: LongInt; out_: PPThebesShape): LongInt; cdecl;
  thebes_chebyshev_new_rev: function(r_v, eps: Double; n: LongInt; out_: PPThebesShape): LongInt; cdecl;
  thebes_spectrum_oriented: function(shape: PThebesShape; n_lambda: LongInt; lambda, n: PDouble; n_host: Double;
    nmax, nquad: LongInt; opts: PThebesOptions; orient: PThebesOrientation; stokes, out_: PDouble): LongInt; cdecl;
  thebes_tmatrix_oriented: function(t: PThebesTMatrix; orient: PThebesOrientation; stokes, out_: PDouble): LongInt; cdecl;
  // Near field at points of the lab frame; E and H get 6 doubles per point (lab x, y, z, re/im), H in units of E0/Z
  thebes_field: function(t: PThebesTMatrix; inc: PThebesIncidence; n: LongInt; x, y, z, E, H: PDouble): LongInt; cdecl;
  // Automatic nmax and nquad with the estimated relative error of Cext; nmax or nquad > 0 on entry are kept.
  // The _range form chooses one pair for a whole spectrum (n as in thebes_spectrum)
  thebes_estimate_nmax_nquad_err: function(shape: PThebesShape; k, m_re, m_im: Double; opts: PThebesOptions; accuracy: Double;
    nmax, nquad: PLongInt; err: PDouble): LongInt; cdecl;
  thebes_estimate_nmax_nquad_range: function(shape: PThebesShape; n_lambda: LongInt; lambda, n: PDouble; n_host: Double;
    opts: PThebesOptions; accuracy: Double; nmax, nquad: PLongInt; err: PDouble): LongInt; cdecl;
  // Quick estimate of the relative error of Cext for given nmax and nquad: the larger change to nmax + 4 and to 1.5 nquad, at one
  // wavelength (n_lambda = 1) or the worst of a spectrum's estimation wavelengths; wiscombe (may be nil) receives the Wiscombe
  // value, below which the estimate cannot see stable wrong results
  thebes_estimate_error: function(shape: PThebesShape; n_lambda: LongInt; lambda, n: PDouble; n_host: Double; opts: PThebesOptions;
    nmax, nquad: LongInt; err: PDouble; wiscombe: PLongInt): LongInt; cdecl;

// Loads the library, checks its THEBES_ABI_VERSION and resolves all entry points; returns False and fills ErrorMsg on failure
function LoadThebes(const LibName: string; out ErrorMsg: string): Boolean;
function LoadThebes(const LibName: string = ThebesLibraryName): Boolean;
procedure UnloadThebes;
function ThebesLoaded: Boolean;
// Raises EThebesError with the library message when Code is not THEBES_OK
procedure ThebesCheck(Code: LongInt);

implementation

var
  ThebesLib: TLibHandle = NilHandle;

function LoadThebes(const LibName: string; out ErrorMsg: string): Boolean;

  function Bind(var Proc; const Name: string): Boolean;
  begin
    Pointer(Proc) := GetProcedureAddress(ThebesLib, Name);
    Result := Pointer(Proc) <> nil;
    if not Result then
      ErrorMsg := Format('Entry point ''%s'' not found in ''%s''', [Name, LibName]);
  end;

begin
  ErrorMsg := '';
  if ThebesLib <> NilHandle then
    Exit(True);
  ThebesLib := SafeLoadLibrary(LibName);
  if ThebesLib = NilHandle then
  begin
    ErrorMsg := Format('Error loading dynamic library ''%s''', [LibName]);
    Exit(False);
  end;
  Result := Bind(thebes_abi_version, 'thebes_abi_version');
  if Result and (thebes_abi_version() <> ThebesAbiVersion) then
  begin
    ErrorMsg := Format('''%s'' has THEBES binary interface %d; this program needs %d',
      [LibName, thebes_abi_version(), ThebesAbiVersion]);
    Result := False;
  end;
  Result := Result and Bind(thebes_version, 'thebes_version') and Bind(thebes_last_error, 'thebes_last_error') and
    Bind(thebes_set_log, 'thebes_set_log') and Bind(thebes_set_num_threads, 'thebes_set_num_threads') and
    Bind(thebes_options_default, 'thebes_options_default') and Bind(thebes_orientation_default, 'thebes_orientation_default') and
    Bind(thebes_incidence_default, 'thebes_incidence_default') and Bind(thebes_spheroid_new_rev, 'thebes_spheroid_new_rev') and
    Bind(thebes_spheroid_new, 'thebes_spheroid_new') and Bind(thebes_nanorod_new, 'thebes_nanorod_new') and
    Bind(thebes_nanorod_new_rev, 'thebes_nanorod_new_rev') and Bind(thebes_chebyshev_new, 'thebes_chebyshev_new') and
    Bind(thebes_chebyshev_new_rev, 'thebes_chebyshev_new_rev') and Bind(thebes_shape_free, 'thebes_shape_free') and
    Bind(thebes_shape_info, 'thebes_shape_info') and Bind(thebes_shape_r, 'thebes_shape_r') and
    Bind(thebes_tmatrix_new, 'thebes_tmatrix_new') and Bind(thebes_estimate_nmax_nquad, 'thebes_estimate_nmax_nquad') and
    Bind(thebes_estimate_nmax_nquad_err, 'thebes_estimate_nmax_nquad_err') and
    Bind(thebes_estimate_nmax_nquad_range, 'thebes_estimate_nmax_nquad_range') and
    Bind(thebes_estimate_error, 'thebes_estimate_error') and
    Bind(thebes_tmatrix_free, 'thebes_tmatrix_free') and Bind(thebes_tmatrix_info, 'thebes_tmatrix_info') and
    Bind(thebes_tmatrix_oa, 'thebes_tmatrix_oa') and Bind(thebes_tmatrix_block, 'thebes_tmatrix_block') and
    Bind(thebes_fixed, 'thebes_fixed') and Bind(thebes_coefficients, 'thebes_coefficients') and
    Bind(thebes_surface_field, 'thebes_surface_field') and Bind(thebes_field, 'thebes_field') and
    Bind(thebes_scattering_matrix, 'thebes_scattering_matrix') and Bind(thebes_spectrum, 'thebes_spectrum') and
    Bind(thebes_spectrum_oriented, 'thebes_spectrum_oriented') and Bind(thebes_tmatrix_oriented, 'thebes_tmatrix_oriented') and
    Bind(thebes_eps, 'thebes_eps') and Bind(thebes_index, 'thebes_index');
  if not Result then
    UnloadThebes;
end;

function LoadThebes(const LibName: string): Boolean;
var
  Msg: string;
begin
  Result := LoadThebes(LibName, Msg);
end;

procedure UnloadThebes;
begin
  if ThebesLib <> NilHandle then
    FreeLibrary(ThebesLib);
  ThebesLib := NilHandle;
end;

function ThebesLoaded: Boolean;
begin
  Result := ThebesLib <> NilHandle;
end;

procedure ThebesCheck(Code: LongInt);
var
  E: EThebesError;
begin
  if Code = THEBES_OK then
    Exit;
  E := EThebesError.CreateFmt('thebes error %d: %s', [Code, string(thebes_last_error())]);
  E.Code := Code;
  raise E;
end;

finalization
  UnloadThebes;

end.
