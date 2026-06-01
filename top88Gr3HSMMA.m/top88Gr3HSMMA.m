function top88Gr3HSMMA(nelx,nely,volfrac,penal,rmin,ft,previewonly,geomimg)
% previewonly (optional, default 0): if 1, only draw the geometry preview
%   (voids / solid ring / mount-load nodes / bolt-support nodes) and return,
%   so hole positions can be checked instantly without running the optimizer.
% geomimg (optional): path to a reference sketch (e.g. 'Target geometry.png').
%   If given, the geometry (design region, voids, holes, supports) is IMPORTED
%   from that picture via geom_from_image instead of the parametric fractions.
if nargin < 7, previewonly = 0; end
if nargin < 8, geomimg = ''; end

%% ===================== STAGE CONFIG (design-journey toggles) =============
% Flip these to reproduce each checkpoint of the journey. Defaults = the full
% Stage-7 design (everything on). Earlier stages:
%   Stage 2: useProbWeights=0; useAM=0; useHS=0; useRobust=0;   (OC)
%   Stage 3: useProbWeights=1; useAM=0; useHS=0; useRobust=0;   (OC)
%   Stage 4: useAM=1;          useHS=0; useRobust=0;            (OC)
%   Stage 5: useAM=1;          useHS=1; useRobust=0;            (MMA)
%   Stage 6: useAM=1;          useHS=1; useRobust=1;            (MMA)
%
% Load cases on the mount hole: rows = [angle_deg, magnitude, probability].
%   angle = force direction (deg, CCW from +x; -90 = straight down).
%   The force is distributed over the mount-hole rim nodes (Papers 1,2).
% 10 load cases: the shaft can push in any in-plane direction, so sample 10
% directions evenly around the full circle, equally likely. Robust to load
% direction and encourages an omnidirectionally-stiff, dispersed structure.
nLCwanted = 10;
angs = -180 : 360/nLCwanted : 180;  angs(end) = [];           % 10 directions, 36 deg apart
loadcases = [angs(:), ones(nLCwanted,1), ones(nLCwanted,1)/nLCwanted];
useProbWeights = 1;   % 1 = probability weights (Stage 3+); 0 = equal weights (Stage 2)
useAM      = 0;       % Stage 4: Langelaar additive-manufacturing overhang filter (OFF: manufacturability not yet in scope)
baseplate  = 'S';     % AM build direction baseplate: 'N' 'E' 'S' 'W'
useHS      = 1;       % Stage 5: Heaviside projection + beta-continuation (uses MMA)
eta        = 0.5;     % Heaviside projection threshold
useRobust  = 1;       % Stage 6: bolt-failure robustness constraint (ON: forces every bolt onto a real load path, no floating supports)
tau        = 0.2;     % max allowed relative compliance rise if one bolt fails (tightened 0.5->0.2 so
                      % the design can't survive on two bolts alone -> forces bolt 3 onto a load path)
maxloop    = 300;     % iteration cap (raised so beta-continuation can climb to a crisp level)
% --- Option C: keep the imported silhouette SHAPE fixed, optimize interior --
fixedBoundary = 0;    % 0 = boundary is free (topology-optimized); only hole positions stay fixed
boundaryWidth = 1;    % thickness (in elements) of that fixed solid border
ringW         = 1;    % uniform thickness (in elements) of the solid ring kept around EVERY hole
% --- Connectivity guarantee (hard requirement: no floating holes) --------
useTie        = 1;    % 1 = lock thin SOLID bridges so every hole is tied into one connected body
tieW          = 1.5;  % tie half-width (elements) -> a solid bridge ~2*tieW wide
% --- Design-region SHAPE: narrow band hugging the holes/struts -----------
% Instead of the wide parametric bracket, make the grey design region a TUBE of
% half-width bandW around the hole-to-hole struts, so it follows the holes.
useBand       = 1;    % 1 = design region = band around the struts; 0 = original parametric silhouette
bandW         = 20;   % band half-width (elements): bigger = wider grey around the struts
% --- Stage 7+: local volume (infill) constraint -- DISPERSE the mass ------
% Jun Wu et al. (2017) bone-like infill: cap the material density inside every
% r_hat-neighbourhood so the optimizer cannot pile all mass in the loaded corner.
useInfill = 1;        % 1 = local volume constraint (uniform porous dispersion) -- Jun Wu Infill.m method
vol_local = 0.3;      % max local volume fraction within radius r_hat (lower = more porous/dispersed; MUST stay > volfrac)
r_hat     = 20;       % radius (elements) over which local volume is measured (cell size of the infill)
pInfill   = 16;       % p-norm exponent aggregating the per-element local-volume limits into one constraint
% --- Per-strut equal-material regions -- balance mass across the struts ---
% Split the design domain into one region per strut (each link between holes)
% and force every region to hold the SAME amount of design material.
useRegions = 0;       % 1 = equal design-material volume in every per-strut region
% =========================================================================
% =========================================================================
% top88_group3.m  --  ME46325 Computational Design, Group 3
% 2D density-based topology optimization of a powertrain mounting bracket.
% Built on the 88-line code (Andreassen et al. 2011, top88) using the OC
% optimizer + density filter, extended with our bracket geometry.
%
% FULL design journey (reproduce each stage via the STAGE CONFIG toggles below):
%   Stage 0-1 : mount hole + solid ring + 3 bolt holes as passive void/supports
%   Stage 2-3 : multiple load cases on the mount hole (equal / probability weights)
%   Stage 4   : Langelaar additive-manufacturing overhang filter
%   Stage 5   : Heaviside projection + beta-continuation (optimizer OC -> MMA)
%   Stage 6   : bolt-failure robustness constraint g_k <= tau (MMA)
%   filter chain: x -> density filter -> AM filter -> Heaviside -> SIMP
%
% References (full design uses all four):
%   [1] Zhao et al. (2015), Adv. Mech. Eng. 7(6).  DOI:10.1177/1687814015591317
%       -> bracket archetype, bolt holes as supports, mount ring as non-design,
%          modified-SIMP, volume-fraction constraint (~0.5).
%   [2] Guest & Igusa (2008), CMAME 198(1):116-124. DOI:10.1016/j.cma.2008.04.009
%       -> probability-weighted multiple load cases (Stage 2-3).
%   [3] Vadillo et al. (2025), SMO. DOI:10.1007/s00158-025-04090-z  &
%       Langelaar (2017), SMO 55(3):871-883. DOI:10.1007/s00158-016-1522-2
%       -> AM filter + Heaviside projection / beta-continuation (Stage 4-5).
%   [4] Mogami et al. (2006), SMO 32(4):299-311. DOI:10.1007/s00158-006-0039-5
%       -> bolt-failure robustness constraint (Stage 6).
%
% Run example:
%   top88Gr3HSMMA(240,120,0.5,3,2,2)        % wide 2:1 domain (matches grey target)
%   top88Gr3HSMMA(240,120,0.5,3,2,2,1)      % previewonly: check holes/load/supports first
% =========================================================================

%% MATERIAL PROPERTIES
E0 = 1;            % Young's modulus of solid material
Emin = 1e-9;       % Young's modulus of void (Ersatz, modified SIMP)
nu = 0.3;          % Poisson's ratio (plane stress)

%% PREPARE FINITE ELEMENT ANALYSIS (Q4 plane-stress element, top88 standard)
A11 = [12  3 -6 -3;  3 12  3  0; -6  3 12 -3; -3  0 -3 12];
A12 = [-6 -3  0  3; -3 -6 -3 -6;  0 -3 -6  3;  3 -6  3 -6];
B11 = [-4  3 -2  9;  3 -4 -9  4; -2 -9 -4 -3;  9  4 -3 -4];
B12 = [ 2 -3  4 -9; -3  2  9 -2;  4  9  2  3; -9 -2  3  2];
KE = 1/(1-nu^2)/24*([A11 A12;A12' A11]+nu*[B11 B12;B12' B11]);
nodenrs = reshape(1:(1+nelx)*(1+nely),1+nely,1+nelx); % node indices as matrix
edofVec = reshape(2*nodenrs(1:end-1,1:end-1)+1,nelx*nely,1); % elements' top left node x disp
edofMat = repmat(edofVec,1,8)+repmat([0 1 2*nely+[2 3 0 1] -2 -1],nelx*nely,1);
iK = reshape(kron(edofMat,ones(8,1))',64*nelx*nely,1);
jK = reshape(kron(edofMat,ones(1,8))',64*nelx*nely,1);

%% ----------------------------------------------------------------------
%% GEOMETRY DEFINITION (all parametric, in element/node-grid coordinates)
%% ----------------------------------------------------------------------
% Element-center grid (one point per element) and node grid (one per node).
[Xel, Yel] = meshgrid(1:nelx, 1:nely);     % element-center grid ...
Xel = Xel - 0.5; Yel = Yel - 0.5;          % ... shifted to true element centers
[Xnd, Ynd] = meshgrid(0:nelx, 0:nely);     % node grid

if isempty(geomimg)
% ====================== PARAMETRIC GEOMETRY (fractions) ==================
% --- Mount hole (powertrain attachment): circular hole + solid ring -----
% Sits in the lower-left corner lobe (big loaded hole in Paper 1, Fig. 3).
holeR = 0.05*nelx;                         % <-- ONE radius shared by every hole
xhole = 0.13*nelx; yhole = 0.72*nely;      % mount-hole center (lower-left arm, where the load arrow is)
rinhole = holeR; routhole = 1.6*holeR;     % inner radius (void) / outer radius (solid ring)
dhole = sqrt((Xel - xhole).^2 + (Yel - yhole).^2);   % element-center distance to mount hole
hole_void    = (dhole <= rinhole);                   % void interior of mount hole
hole_ringmat = (dhole > rinhole) & (dhole <= routhole); % solid non-design ring

% --- 3 bolt holes (structural supports): parametric list [cx, cy, r] ----
% These holes are passive VOID; their boundary nodes are the fixed DOFs.
% Centers are given as fractions of the domain so they scale with the mesh.
% One bolt in each corner of the design region (Paper 1, Fig. 3 layout).
% NOTE: tune these so the holes land inside the gray design region; use the
%       previewonly=1 mode to check placement against the void masks.
topY = 0.16*nely;                             % <-- shared height of the TWO top holes
boltholes = [ 0.36*nelx,  topY,       holeR;   % bolt 1 (upper-left circle)
              0.77*nelx,  topY,       holeR;   % bolt 2 (upper-right circle)
              0.92*nelx,  0.435*nely, holeR ]; % bolt 3 (centred in the right lobe)
nBolts = size(boltholes,1);

% Element mask: interior of every bolt hole is void.
bolt_void = false(nely,nelx);
for b = 1:nBolts
  dbolt = sqrt((Xel - boltholes(b,1)).^2 + (Yel - boltholes(b,2)).^2);
  bolt_void = bolt_void | (dbolt <= boltholes(b,3));
end

% --- Frame-shaping voids (white region), unchanged from Stage 0 ---------
% Void upper left triangle
a_topl = 0.32*nelx; b_left = 0.64*nely;
topleft_void = (Xel/ a_topl + Yel/ b_left <=1);
% Void upper right triangle
a_topr = 0.18*nelx; b_right = 0.35*nely;
topright_void = ((nelx - Xel) / a_topr + Yel / b_right <= 1);
% Void lower left triangle
x_left = 0.16 * nelx;   w_bot_left = 0.26 * nelx;   h_outer_bot = 0.50 * nely;
botleft_void = (Xel >= x_left) & (Xel <= x_left + w_bot_left) & ...
               (((x_left + w_bot_left) - Xel) / w_bot_left + (nely - Yel) / h_outer_bot <= 1);
% Void middle square
w_rect = 0.40*nelx; x_rect = x_left+w_bot_left;
bot_rect_void = (Xel >= x_rect) & (Xel <= x_rect + w_rect) & ((nely - Yel) <= h_outer_bot);
% Void right square
h_bot_right = 0.20*nely; x_rect2 = x_rect+w_rect;
bot_rect2_void = (Xel >= x_rect2) & (Xel <= nelx) & ((nely - Yel) <= h_bot_right);
% Void lower right triangle
y_bot = h_outer_bot - h_bot_right; w_bot_right = nelx - x_rect2;
X_local = Xel - x_rect2; Y_local = (nely - h_bot_right) - Yel;
bot_right_void = (Xel >= x_rect2) & (Xel <= nelx) & (Y_local >= 0) & ...
                (X_local / w_bot_right + Y_local / y_bot <= 1);

% --- Combined region masks ---------------------------------------------
% Passive VOID  = mount-hole interior + bolt-hole interiors + frame voids.
% Passive SOLID = solid rings around the holes (density fixed at 1).
% DESIGN region = the gray BRACKET SILHOUETTE only (NOT the full rectangle):
%                 the frame-shaping voids above carve the domain down to the
%                 bracket outline, so the optimizer starts from / stays inside
%                 that shape and the result follows it. It never uses the white
%                 corners of the full rectangle.
total_void = hole_void | bolt_void | topleft_void | topright_void | ...
             botleft_void | bot_rect_void | bot_rect2_void | bot_right_void;
passive_solid = false(nely,nelx);   % no solid ring -- every hole is just a void

% else
% % ====================== IMPORTED GEOMETRY (from a sketch) ================
% % Read design region / voids / holes / load straight from the reference PNG.
% G = geom_from_image(geomimg, nelx, nely, 1);   % 1 = show detection debug figure
% total_void    = G.void;        % white background + bolt holes + load hole
% passive_solid = G.ring;        % solid non-design ring around the load hole
% boltholes     = G.boltholes;   nBolts = size(boltholes,1);
% xhole = G.xhole;   yhole = G.yhole;
% rinhole = G.rinhole;   routhole = G.routhole;
end

%% ----------------------------------------------------------------------
%% REGION ASSEMBLY  (silhouette / fixed boundary / holes-stay rings)
%% ----------------------------------------------------------------------
% Both geometry branches above give: total_void, passive_solid, the hole list
% (boltholes) and the mount-hole params (xhole/yhole/rinhole/routhole). Here we
% turn that into the three masks the optimizer uses, and apply Option C:
%   * silhouette  = the bracket outline (everything that is NOT background void)
%   * holes       = mount + bolt interiors (always void)
%   * passive_solid = a fixed solid BORDER around the silhouette  (Option C)
%                     + a solid RING around every hole (so holes never vanish)
%   * design_mask = silhouette interior that the optimizer may carve
mount_void = (sqrt((Xel-xhole).^2 + (Yel-yhole).^2) <= rinhole);
bolt_void  = false(nely,nelx);
for b = 1:nBolts
  bolt_void = bolt_void | (sqrt((Xel-boltholes(b,1)).^2 + (Yel-boltholes(b,2)).^2) <= boltholes(b,3));
end
holes      = mount_void | bolt_void;

% Struts = minimum spanning tree of the hole centres. Shared by the band
% silhouette (here), the connectivity ties, and the per-strut regions.
if useBand || useTie || useRegions
  pts = [xhole, yhole; boltholes(:,1:2)];        % hole centres: mount first, then bolts
  np  = size(pts,1);
  inT = false(np,1); inT(1) = true;  edges = zeros(np-1,2);  ne = 0;
  while ~all(inT)                                % Prim's MST (no toolbox)
    best = inf; bi = 0; bj = 0;
    for ii = find(inT)'
      for jj = find(~inT)'
        dij = hypot(pts(ii,1)-pts(jj,1), pts(ii,2)-pts(jj,2));
        if dij < best, best = dij; bi = ii; bj = jj; end
      end
    end
    ne = ne+1; edges(ne,:) = [bi bj]; inT(bj) = true;
  end
end

if useBand
  % design region = a tube of half-width bandW around the strut chain, so the
  % grey hugs the holes/struts instead of the wide parametric bracket.
  dStrut = inf(nely,nelx);
  for e = 1:ne
    A = pts(edges(e,1),:); B = pts(edges(e,2),:);
    AB = B - A; L2 = max(AB*AB', eps);
    t  = min(1, max(0, ((Xel-A(1))*AB(1) + (Yel-A(2))*AB(2))/L2));
    px = A(1) + t*AB(1); py = A(2) + t*AB(2);
    dStrut = min(dStrut, sqrt((Xel-px).^2 + (Yel-py).^2));
  end
  silhouette = (dStrut <= bandW) | holes;    % narrow band hugging the struts/holes
else
  silhouette = ~total_void | holes;          % original parametric bracket silhouette
end

% solid rings around every hole (mount + bolts) -> holes can never disappear
% Uniform ring: each ring is exactly ringW elements thick, measured outward
% from that hole's own rim, so the mount ring and the bolt rings look the same.
dm = sqrt((Xel-xhole).^2 + (Yel-yhole).^2);
allrings = (dm > rinhole) & (dm <= rinhole + ringW);
for b = 1:nBolts
  d = sqrt((Xel-boltholes(b,1)).^2 + (Yel-boltholes(b,2)).^2);
  allrings = allrings | (d > boltholes(b,3) & d <= boltholes(b,3)+ringW);
end
passive_solid = passive_solid | allrings;

% --- Connectivity ties: thin solid bridges so NO hole floats -------------
% Lock a thin solid bridge along each strut (the MST edges computed above) so
% every hole is tied into one connected skeleton. Bridges are clipped to the
% silhouette and never enter a hole. (Set useTie=0 to drop them -- with a narrow
% band they are usually redundant, since the band is already a connected tube.)
if useTie
  tie = false(nely,nelx);
  for e = 1:ne
    A = pts(edges(e,1),:); B = pts(edges(e,2),:);
    AB = B - A; L2 = AB*AB';
    if L2 < eps, continue; end
    t  = ((Xel-A(1))*AB(1) + (Yel-A(2))*AB(2)) / L2;   % projection param onto AB
    t  = min(1, max(0, t));                            % clamp to the finite segment
    px = A(1) + t*AB(1); py = A(2) + t*AB(2);          % nearest point on segment
    tie = tie | (sqrt((Xel-px).^2 + (Yel-py).^2) <= tieW);
  end
  passive_solid = passive_solid | (tie & silhouette & ~holes);  % solid, inside shape, not in holes
end

% Option C: lock a solid border band so the silhouette SHAPE stays rigid
if fixedBoundary
  passive_solid = passive_solid | boundary_band(silhouette, boundaryWidth);
end

% final, mutually-exclusive masks
passive_solid = passive_solid & silhouette & ~holes;   % solid only inside, not in holes
total_void    = ~silhouette | holes;                   % background + holes are void
design_mask   = silhouette & ~passive_solid & ~holes;  % free design variables
ndesign       = max(nnz(design_mask),1);               % # free cells (for volfrac)
solidcount    = nnz(passive_solid);                    % # locked-solid cells

% --- Per-strut regions: one area per strut, each holding equal material ---
% Assign every design element to the NEAREST strut (MST edge). The optimizer is
% then forced (see the iReg constraints) to put the SAME amount of material in
% each region, so the mass is split evenly across the three struts.
if useRegions
  nReg  = ne;                                          % one region per strut
  regID = zeros(nely,nelx);  bestd = inf(nely,nelx);
  for e = 1:ne
    A = pts(edges(e,1),:); B = pts(edges(e,2),:);
    AB = B - A; L2 = max(AB*AB', eps);
    t  = min(1, max(0, ((Xel-A(1))*AB(1) + (Yel-A(2))*AB(2))/L2));
    px = A(1) + t*AB(1); py = A(2) + t*AB(2);
    dseg = (Xel-px).^2 + (Yel-py).^2;                  % squared distance to this strut
    upd = dseg < bestd;  bestd(upd) = dseg(upd);  regID(upd) = e;
  end
  regMask = cell(nReg,1);
  for e = 1:nReg, regMask{e} = design_mask & (regID==e); end
  Vtar = volfrac*ndesign/nReg;                         % equal material budget per region
end

%% ----------------------------------------------------------------------
%% LOADS AND SUPPORTS
%% ----------------------------------------------------------------------
ndof = 2*(nely+1)*(nelx+1);
% --- SUPPORTS: fix the boundary nodes of each bolt hole (Paper 1/4) ------
% A bolt clamps the material around its hole, so we fix all nodes on/inside
% each bolt-hole rim in x and y. We store EACH bolt's node set separately so
% Stage 6 can release one bolt at a time (bolt-failure scenarios).
tolnode = 1.0;
boltnodes = cell(nBolts,1);
for b = 1:nBolts
  dbn = sqrt((Xnd - boltholes(b,1)).^2 + (Ynd - boltholes(b,2)).^2);
  boltnodes{b} = find(dbn <= boltholes(b,3) + tolnode);
end
fixed_nodes  = unique(cat(1,boltnodes{:}));        % nominal: all bolts fixed
fixeddofs    = [2*fixed_nodes-1; 2*fixed_nodes];
alldofs      = 1:ndof;
freedofs_nom = setdiff(alldofs,fixeddofs);
% per-bolt failure scenarios: bolt k released, the other bolts still fixed
freedofs_fail = cell(nBolts,1);
for k = 1:nBolts
  others  = unique(cat(1, boltnodes{setdiff(1:nBolts,k)}));
  fdofs_k = [2*others-1; 2*others];
  freedofs_fail{k} = setdiff(alldofs, fdofs_k);
end

% --- LOADS: several distributed load cases around the mount-hole rim -----
% Each load case = one column of F: a force of given direction+magnitude
% spread over the mount-hole rim nodes (Papers 1,2). angle -90 = straight
% down, reproducing the Stage-0 single load.
dhole_nodes = sqrt((Xnd - xhole).^2 + (Ynd - yhole).^2);
load_nodes  = find(abs(dhole_nodes - rinhole) <= 1.0);
num_ln = numel(load_nodes);
nLC = size(loadcases,1);
F = sparse(ndof, nLC);
for i = 1:nLC
  ang = loadcases(i,1)*pi/180;  mag = loadcases(i,2);
  F(2*load_nodes-1, i) = mag*cos(ang)/num_ln;   % x-component, distributed
  F(2*load_nodes,   i) = mag*sin(ang)/num_ln;   % y-component, distributed
end
% load-case weights: probabilities (Paper 2) or equal (Stage 2); normalised
if useProbWeights, w = loadcases(:,3); else w = ones(nLC,1); end
w = w/sum(w);
U = zeros(ndof,1);

%% ----------------------------------------------------------------------
%% GEOMETRY PREVIEW (sanity-check hole/load/support placement)
%% ----------------------------------------------------------------------
% Colour code: white = void, light gray = design region, dark gray = solid
% ring. Red dots = mount-hole load nodes. Blue dots = bolt-hole fixed nodes.
preview = 0.7*ones(nely,nelx);       % design region (light gray)
preview(total_void)    = 1.0;        % void (white)
if useRegions                        % tint each per-strut region a distinct gray level
  for e = 1:nReg, preview(regMask{e}) = 0.45 + 0.18*(e-1); end
end
preview(passive_solid) = 0.3;        % solid ring/ties (dark gray) -- drawn on top
figure(2); clf; colormap(gray);
set(gcf,'Position',[200 120 700 700]);                 % roomy, squarish window
imagesc(preview); caxis([0 1]); axis equal; axis off; hold on;
% (load/support markers omitted -- holes shown as plain voids only)
% 10% margin all around so nothing is clipped by the axes/figure edge
xlim([-0.10*nelx, 1.10*nelx]); ylim([-0.10*nely, 1.10*nely]);
title('Geometry preview: white = void, gray = design region');
hold off; drawnow;
if previewonly, return; end   % stop here when only checking the geometry





    
%% PREPARE FILTER
iH = ones(nelx*nely*(2*(ceil(rmin)-1)+1)^2,1);
jH = ones(size(iH));
sH = zeros(size(iH));
k = 0;
for i1 = 1:nelx
  for j1 = 1:nely
    e1 = (i1-1)*nely+j1;
    for i2 = max(i1-(ceil(rmin)-1),1):min(i1+(ceil(rmin)-1),nelx)
      for j2 = max(j1-(ceil(rmin)-1),1):min(j1+(ceil(rmin)-1),nely)
        e2 = (i2-1)*nely+j2;
        k = k+1;
        iH(k) = e1;
        jH(k) = e2;
        sH(k) = max(0,rmin-sqrt((i1-i2)^2+(j1-j2)^2));
      end
    end
  end
end
H = sparse(iH,jH,sH);
Hs = sum(H,2);

%% PREPARE PDE FILTER (for the local-volume / infill constraint, Jun Wu 2017)
% A Helmholtz-type PDE filter computes the neighbourhood-averaged density over
% radius r_hat. x_pde_hat = TF'*(KF \ (TF*xPhys)) gives each element's LOCAL
% volume fraction; the p-norm of that field is then capped at vol_local.
if useInfill
  edofVecF = reshape(nodenrs(1:end-1,1:end-1),nelx*nely,1);
  edofMatF = repmat(edofVecF,1,4)+repmat([0 nely+(1:2) 1],nelx*nely,1);
  iKF = reshape(kron(edofMatF,ones(4,1))',16*nelx*nely,1);
  jKF = reshape(kron(edofMatF,ones(1,4))',16*nelx*nely,1);
  iTF = reshape(edofMatF,4*nelx*nely,1);
  jTF = reshape(repmat(1:nelx*nely,4,1)',4*nelx*nely,1);
  sTF = repmat(1/4,4*nelx*nely,1);
  TF  = sparse(iTF,jTF,sTF);
  RminF = r_hat/2/sqrt(3);
  KEF = RminF^2*[4 -1 -2 -1; -1 4 -1 -2; -2 -1 4 -1; -1 -2 -1 4]/6 + ...
              [4 2 1 2; 2 4 2 1; 1 2 4 2; 2 1 2 4]/36;
  sKF = reshape(KEF(:)*ones(1,nelx*nely),16*nelx*nely,1);
  KF  = sparse(iKF,jKF,sKF);
  LF  = chol(KF,'lower');
  % p-norm target: if every cell sat exactly at vol_local, the p-norm would equal this.
  vol_local_pNorm = (nelx*nely*vol_local^pInfill)^(1/pInfill);
  dmask = double(design_mask(:));   % local volume is measured on DESIGN material only
end

%% INITIALIZE ITERATION
% (ported from top88HSmma.m line 57 onward, adapted to this bracket project:
%  multi-load weighted FE, AM overhang filter, Heaviside projection, and the
%  bolt-failure robustness constraint. The LIVE PLOT below reproduces the exact
%  5-subplot figure(3) layout of top88HSmma so the optimization is watchable.)
if ft ~= 2
  warning('top88Gr3HSMMA: extended stages use the density filter; treating ft as 2.');
end
% Pack everything the FE / filter-chain helpers need into a struct P, so the
% subfunctions stay clean (no giant argument lists). P.beta/P.denom change with
% the Heaviside continuation, so P is re-passed each call.
P.H=H; P.Hs=Hs; P.KE=KE; P.iK=iK; P.jK=jK; P.edofMat=edofMat;
P.penal=penal; P.E0=E0; P.Emin=Emin; P.nely=nely; P.nelx=nelx; P.ndof=ndof;
P.kart = 1e-8;   % weak artificial ground (vs solid E0=1) so bolt-failure solves stay finite & differentiable
P.useAM=useAM; P.useHS=useHS; P.baseplate=baseplate; P.eta=eta;
P.total_void=total_void; P.passive_solid=passive_solid;
P.nLC=nLC; P.F=F; P.w=w;
P.beta = 1;                                    % Heaviside sharpness (ramped if useHS)
P.denom = tanh(P.beta*eta)+tanh(P.beta*(1-eta));

x = repmat(volfrac,nely,nelx);
x(total_void)=0; x(passive_solid)=1;           % holes void, ring solid
[xPhys,st] = chainForward(x,P);

useMMA = useHS || useRobust;                    % OC: Stage 2-4 (volume only)
                                                % MMA: Stage 5-6 (HS / bolt-failure)
useMMA = useMMA || useInfill || useRegions;     % these extra constraints also need MMA
if useMMA
  m = 1;                                          % constraint 1 = global volume
  if useRobust,  iBolt = m + (1:nBolts); m = m + nBolts; end  % bolt-failure constraints
  if useInfill,  iInf  = m + 1;          m = m + 1;      end  % local-volume (infill) constraint
  if useRegions, iReg  = m + (1:nReg);   m = m + nReg;   end  % per-strut equal-material constraints
  n = nelx*nely;
  % IMPORTANT: keep full [0,1] bounds for ALL variables. Setting xmin==xmax on
  % passive cells makes MMA divide by (xmax-xmin)=0 -> NaN -> singular subsolv.
  % Passive cells are instead frozen by overwriting x after each MMA step
  % (below) and by the zero sensitivities from chainBack.
  xminvec = zeros(n,1);  xmaxvec = ones(n,1);
  low = xminvec;  upp = xmaxvec;
  cMMA = 1000*ones(m,1); dMMA = zeros(m,1); a0MMA = 1; aMMA = zeros(m,1);
  asyinitMMA = 0.5;
  xold1 = x(:);  xold2 = x(:);
end

objhist = nan(1,maxloop);  volhist = nan(1,maxloop);
loop = 0;  change = 1;  loopbeta = 0;

%% START ITERATION
while (change > 0.01) && (loop < maxloop)
  loop = loop + 1;  loopbeta = loopbeta + 1;
  %% ---- current printed shape (filter chain) + weighted multi-load FE ----
  [xPhys,st] = chainForward(x,P);
  [cW,ceW]   = solveWeighted(xPhys, freedofs_nom, P);     % nominal weighted compliance
  dcn_dxbar  = -penal*(E0-Emin)*xPhys.^(penal-1).*ceW;    % d(obj)/d(xbar)
  df0  = chainBack(dcn_dxbar, P, st);                     % chain-rule -> d(obj)/dx
  dvol = chainBack(ones(nely,nelx), P, st);               % d(volume)/dx

  if ~useMMA
    %% ===== OC UPDATE (Stages 2-4: single volume constraint) =====
    dc = df0;  dv = max(dvol,1e-10);   % floor avoids 0/0 if AM saturates dv
    l1 = 0; l2 = 1e9; move = 0.2;
    while (l2-l1)/(l1+l2) > 1e-3
      lmid = 0.5*(l1+l2);
      xnew = max(0,max(x-move,min(1,min(x+move, x.*sqrt(max(0,-dc./dv/lmid))))));
      xnew(total_void)=0; xnew(passive_solid)=1;
      xPhys = chainForward(xnew,P);                       % recompute chain for volume
      % volume of the DESIGN region only (exclude the locked-solid border/rings)
      if sum(xPhys(:))-solidcount > volfrac*ndesign, l1 = lmid; else l2 = lmid; end
    end
    gtxt = '';
  else
    %% ===== MMA UPDATE (Stage 5: volume; Stage 6: + bolt-failure g_k) =====
    if loop==1, f0fac = 10/cW; end                        % normalise objective
    f0val = cW*f0fac;  df0dx = df0(:)*f0fac;  df0dx2 = 0*df0dx;
    fval = zeros(m,1);  dfdx = zeros(m,n);
    % constraint 1: volume of the DESIGN region  V_design/V* - 1 <= 0
    fval(1)   = (sum(xPhys(:))-solidcount)/(volfrac*ndesign) - 1;
    dfdx(1,:) = dvol(:)'/(volfrac*ndesign);
    % bolt-failure robustness constraints: g_k = c_fail,k/c_nom - 1 - tau <= 0
    gk_vals = zeros(nBolts,1);
    if useRobust
      for k = 1:nBolts
        [cfk,cefk]  = solveWeighted(xPhys, freedofs_fail{k}, P);  % bolt k released
        if ~isfinite(cfk)        % released bolt left a mechanism -> singular FE
          cfk = 100*cW;          % treat as catastrophic but FINITE (keeps MMA stable)
          dcfk_dxbar = zeros(nely,nelx);   % no usable gradient this iteration
        else
          dcfk_dxbar = -penal*(E0-Emin)*xPhys.^(penal-1).*cefk;
        end
        gk_vals(k)       = cfk/cW - 1;
        fval(iBolt(k))   = gk_vals(k) - tau;
        drk_dxbar        = (dcfk_dxbar*cW - cfk*dcn_dxbar)/cW^2;   % quotient rule
        gk               = chainBack(drk_dxbar, P, st);
        dfdx(iBolt(k),:) = gk(:)';
      end
    end
    % local-volume (infill) constraint: the p-norm of the neighbourhood density of
    % the DESIGN material must stay <= vol_local, so the mass spreads out (Jun Wu 2017).
    if useInfill
      xloc = TF'*(LF'\(LF\(TF*(xPhys(:).*dmask))));    % local volume fraction (design material)
      Sloc = sum(xloc.^pInfill);
      fval(iInf)   = Sloc^(1/pInfill)/vol_local_pNorm - 1;
      dpn  = Sloc^(1/pInfill-1) * xloc.^(pInfill-1);   % d(pNorm)/d(xloc)
      gpde = TF'*(LF'\(LF\(TF*dpn)));                  % back through the symmetric PDE filter
      gI   = chainBack(reshape(dmask.*gpde, nely,nelx), P, st);   % -> d/dx (filter chain)
      dfdx(iInf,:) = gI(:)'/vol_local_pNorm;
    end
    % per-strut equal-material constraints: each region must hold >= Vtar material.
    % Combined with the global volume cap (sum <= V*), and since nReg*Vtar = V*,
    % the lower bounds force every region to hold EXACTLY V*/nReg -> equal mass.
    if useRegions
      for e = 1:nReg
        Ve = sum(xPhys(regMask{e}));
        fval(iReg(e))   = 1 - Ve/Vtar;                       % Ve >= Vtar  (<=0 when satisfied)
        dVe = chainBack(double(regMask{e}), P, st);          % d(Ve)/dx
        dfdx(iReg(e),:) = -dVe(:)'/Vtar;
      end
    end
    dfdx2 = 0*dfdx;
    % per-iteration move limit: the local-volume / per-region constraints can
    % oscillate without one.
    xlo = xminvec;  xhi = xmaxvec;
    if useInfill || useRegions
      mv  = 0.1;
      xlo = max(xminvec, x(:)-mv);
      xhi = min(xmaxvec, x(:)+mv);
    end
    [xmma,~,~,~,~,~,~,~,~,low,upp] = mmasub(m,n,loop,x(:),xlo,xhi, ...
        xold1,xold2,f0val,df0dx,df0dx2,fval,dfdx,dfdx2,low,upp, ...
        a0MMA,aMMA,cMMA,dMMA,asyinitMMA);
    xold2 = xold1;  xold1 = x(:);
    xnew = reshape(xmma,nely,nelx);
    xnew(total_void) = 0; xnew(passive_solid) = 1;   % freeze passive cells (bounds stay [0,1])
    gtxt = '';
    if useRobust,  gtxt = [gtxt sprintf('  gmax:%6.3f',max(gk_vals))]; end
    if useInfill,  gtxt = [gtxt sprintf('  vloc:%+5.2f',fval(iInf))];  end  % <0 = local-volume cap satisfied
    if useRegions, gtxt = [gtxt sprintf('  reg:%+5.2f',max(fval(iReg)))]; end % <0 = all regions balanced
  end

  change = max(abs(xnew(:)-x(:)));
  x = xnew;
  xPhys = chainForward(x,P);                               % shape for plot/volume
  objhist(loop) = cW;  volhist(loop) = 100*mean(xPhys(:)); % volume stored in %
  %% PRINT RESULTS
  fprintf(' It.:%4i Obj.:%10.4f Vol.:%6.3f ch.:%6.3f%s\n', ...
          loop, cW, mean(xPhys(:)), change, gtxt);

  %% PLOT DENSITIES, Objectives, etc -- EXACT 5-subplot layout from top88HSmma
  figure (3);
  fig=figure (3);
  ss=get(0,'screensize');
  if (loop>1 && ishandle(fig))
      set(0,'CurrentFigure',fig);
  else
      clf;
  end
  set(fig,'position',[2*ss(3)/3 ss(4)*0.1 ss(3)/3 0.75*ss(4)]);

  subplot(5,1,1);
  colormap(gray);
  imagesc(1-xPhys);
  caxis([0 1]);
  axis equal;
  axis tight;
  title(['xPhy - Area fraction: ',num2str(volhist(loop)),'%']);

  subplot(5,1,2);
  colormap(gray);
  imagesc(1-x)
  caxis([0 1]);
  axis equal;
  axis tight;
  title(['design field x:']);

  ax(2)=subplot(5,1,3);
  imagesc(reshape(df0,nely,nelx))
  axis equal;
  axis tight;
  colorbar;
  % colormap(ax(2),'jet');
  title('Objecitve sensitivity')

  subplot(5,1,4);
  plot(objhist,'b-');
  title(['Objective: ',num2str(cW)]);

  subplot(5,1,5);
  plot(volhist,'r-');
  title('Constraint'); drawnow;

  %% Heaviside beta-continuation (Stage 5+): sharpen gradually, up to 128
  if useHS && (P.beta < 128) && (loopbeta >= 25 || change <= 0.01)
    P.beta  = sqrt(2)*P.beta;
    P.denom = tanh(P.beta*eta)+tanh(P.beta*(1-eta));
    loopbeta = 0;  change = 1;                             % keep iterating after sharpening
    fprintf('  beta increased to %.3g\n', P.beta);
  end
end

% Console summary (paste into the portfolio)
fprintf('\n===== SUMMARY (probW=%d  AM=%d[%s]  HS=%d  robust=%d) =====\n', ...
        useProbWeights, useAM, baseplate, useHS, useRobust);
fprintf(' final weighted compliance : %.4f\n', cW);
fprintf(' final volume fraction     : %.3f (target %.2f)\n', mean(xPhys(:)), volfrac);
if useRobust
  for k = 1:nBolts
    [cfk,~] = solveWeighted(xPhys, freedofs_fail{k}, P);
    rk = cfk/cW - 1;  status = 'OK'; if rk > tau+1e-6, status = 'VIOLATED'; end
    fprintf(' bolt %d failure: dC/C = %+.3f  (tau=%.2f)  %s\n', k, rk, tau, status);
  end
end
end

%% ========================================================================
%% LOCAL HELPER FUNCTIONS (filter chain + multi-load FE)
%% ========================================================================
function [xP, st] = chainForward(xx, P)
% Forward filter chain:  x --density filter--> xTilde --AM filter--> xAM
%                          --Heaviside--> xbar --(impose passive)--> xPhys
st.xtilde = reshape((P.H*xx(:))./P.Hs, P.nely, P.nelx);     % density filter (blur)
if P.useAM
  st.xAM = AMfilter(st.xtilde, P.baseplate);                % overhang filter (print)
else
  st.xAM = st.xtilde;
end
if P.useHS
  xP = (tanh(P.beta*P.eta)+tanh(P.beta*(st.xAM-P.eta)))/P.denom;   % Heaviside (sharpen)
else
  xP = st.xAM;
end
xP(P.total_void)    = 0;     % passive void stays empty
xP(P.passive_solid) = 1;     % passive ring stays solid
end

function g = chainBack(dfdxbar, P, st)
% Back-propagate a sensitivity from xbar to the design variables x, walking
% the chain in reverse: Heaviside -> AM filter -> density filter.
dfdxbar(P.total_void | P.passive_solid) = 0;                % no sensitivity in passive
if P.useHS
  dxbar_dxAM = P.beta*(1-tanh(P.beta*(st.xAM-P.eta)).^2)/P.denom;
  g = dfdxbar.*dxbar_dxAM;
else
  g = dfdxbar;
end
if P.useAM
  [~, g] = AMfilter(st.xtilde, P.baseplate, g);             % AM-filter sensitivity
end
g = reshape(P.H*(g(:)./P.Hs), P.nely, P.nelx);              % density-filter sensitivity
end

function [cW, ceW] = solveWeighted(xP, fdofs, P)
% Weighted multi-load FE solve. Returns the probability-weighted compliance cW
% and the weighted element strain-energy field ceW (for sensitivities).
% fdofs = the free DOFs (changes between nominal and bolt-failure scenarios).
sK = reshape(P.KE(:)*(P.Emin+xP(:)'.^P.penal*(P.E0-P.Emin)),64*P.nelx*P.nely,1);
K  = sparse(P.iK,P.jK,sK);  K = (K+K')/2;
K  = K + P.kart*speye(P.ndof);   % weak artificial ground: when a bolt is released and leaves a
                                 % near-mechanism, this keeps K non-singular so the solve returns a
                                 % large-but-FINITE compliance with a usable gradient (no zero-grad stall).
                                 % At 1e-8 vs solid 1, the nominal solve is unaffected.
cW = 0;  ceW = zeros(P.nely,P.nelx);
for iLC = 1:P.nLC
  Ui = zeros(P.ndof,1);
  Ui(fdofs) = K(fdofs,fdofs)\P.F(fdofs,iLC);
  ce = reshape(sum((Ui(P.edofMat)*P.KE).*Ui(P.edofMat),2),P.nely,P.nelx);
  cW  = cW  + P.w(iLC)*sum(sum((P.Emin+xP.^P.penal*(P.E0-P.Emin)).*ce));
  ceW = ceW + P.w(iLC)*ce;
end
end

function band = boundary_band(mask, width)
% Inner boundary band of a binary mask: the cells within `width` elements of
% the mask edge. Used to lock a solid border around the silhouette (Option C).
% Pure MATLAB (4-connected erosion), so no Image Processing Toolbox needed.
[ny,nx] = size(mask);
er = mask;
for t = 1:width
  up    = [er(2:end,:);   false(1,nx)];   % neighbour below (towards larger row)
  down  = [false(1,nx);   er(1:end-1,:)]; % neighbour above
  left  = [er(:,2:end),   false(ny,1)];   % neighbour to the right
  right = [false(ny,1),   er(:,1:end-1)]; % neighbour to the left
  er = er & up & down & left & right;     % keep only cells whose 4 neighbours are set
end
band = mask & ~er;                        % original minus eroded interior = border
end








