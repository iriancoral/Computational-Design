function top88_group3(nelx,nely,volfrac,penal,rmin,ft,previewonly,geomimg)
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
loadcases = [ -90, 1.0, 0.50;     % static powertrain weight (down)   - most likely
              -55, 0.8, 0.20;     % braking / cornering (down-forward)
             -125, 0.8, 0.20;     % cornering other way (down-back)
              -90, 1.6, 0.10 ];   % pothole shock (down, large)        - rare
useProbWeights = 1;   % 1 = probability weights (Stage 3+); 0 = equal weights (Stage 2)
useAM      = 1;       % Stage 4: Langelaar additive-manufacturing overhang filter
baseplate  = 'S';     % AM build direction baseplate: 'N' 'E' 'S' 'W'
useHS      = 1;       % Stage 5: Heaviside projection + beta-continuation (uses MMA)
eta        = 0.5;     % Heaviside projection threshold
useRobust  = 1;       % Stage 6: bolt-failure robustness constraint  (uses MMA)
tau        = 0.5;     % max allowed relative compliance rise if one bolt fails
maxloop    = 250;     % iteration cap (beta-continuation resets the change counter)
% --- Option C: keep the imported silhouette SHAPE fixed, optimize interior --
fixedBoundary = 1;    % 1 = lock a solid border around the silhouette (rigid shape)
boundaryWidth = 4;    % thickness (in elements) of that fixed solid border
boltRingW     = 3;    % thickness (in elements) of the solid ring kept around each hole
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
%   top88_group3(240,120,0.5,3,2,2)        % wide 2:1 domain (matches grey target)
%   top88_group3(240,120,0.5,3,2,2,1)      % previewonly: check holes/load/supports first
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
% Passive SOLID = mount ring (density fixed at 1).
% DESIGN region = everything else (free density).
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
silhouette = ~total_void | holes;          % bracket shape, hole interiors included

% solid rings around every hole (mount + bolts) -> holes can never disappear
allrings = (sqrt((Xel-xhole).^2 + (Yel-yhole).^2) > rinhole) & ...
           (sqrt((Xel-xhole).^2 + (Yel-yhole).^2) <= routhole);
for b = 1:nBolts
  d = sqrt((Xel-boltholes(b,1)).^2 + (Yel-boltholes(b,2)).^2);
  allrings = allrings | (d > boltholes(b,3) & d <= boltholes(b,3)+boltRingW);
end
passive_solid = passive_solid | allrings;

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
preview(passive_solid) = 0.3;        % solid non-design ring (dark gray)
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






%% INITIALIZE ITERATION
if ft ~= 2
  warning('top88_group3: extended stages use the density filter; treating ft as 2.');
end
% Pack everything the FE / filter-chain helpers need into a struct P, so the
% subfunctions stay clean (no giant argument lists). P.beta/P.denom change with
% the Heaviside continuation, so P is re-passed each call.
P.H=H; P.Hs=Hs; P.KE=KE; P.iK=iK; P.jK=jK; P.edofMat=edofMat;
P.penal=penal; P.E0=E0; P.Emin=Emin; P.nely=nely; P.nelx=nelx; P.ndof=ndof;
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
if useMMA
  if useRobust, m = 1 + nBolts; else m = 1; end   % #constraints (volume [+ bolts])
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
    % constraints 2..1+nBolts: bolt-failure robustness g_k = c_fail,k/c_nom - 1 - tau <= 0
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
        gk_vals(k)  = cfk/cW - 1;
        fval(1+k)   = gk_vals(k) - tau;
        drk_dxbar   = (dcfk_dxbar*cW - cfk*dcn_dxbar)/cW^2;       % quotient rule
        gk          = chainBack(drk_dxbar, P, st);
        dfdx(1+k,:) = gk(:)';
      end
    end
    dfdx2 = 0*dfdx;
    [xmma,~,~,~,~,~,~,~,~,low,upp] = mmasub(m,n,loop,x(:),xminvec,xmaxvec, ...
        xold1,xold2,f0val,df0dx,df0dx2,fval,dfdx,dfdx2,low,upp, ...
        a0MMA,aMMA,cMMA,dMMA,asyinitMMA);
    xold2 = xold1;  xold1 = x(:);
    xnew = reshape(xmma,nely,nelx);
    xnew(total_void) = 0; xnew(passive_solid) = 1;   % freeze passive cells (bounds stay [0,1])
    if useRobust, gtxt = sprintf('  gmax:%6.3f',max(gk_vals)); else gtxt = ''; end
  end

  change = max(abs(xnew(:)-x(:)));
  x = xnew;
  xPhys = chainForward(x,P);                               % shape for plot/volume
  objhist(loop) = cW;  volhist(loop) = mean(xPhys(:));
  %% PRINT + PLOT
  fprintf(' It.:%4i Obj.:%10.4f Vol.:%6.3f ch.:%6.3f%s\n', ...
          loop, cW, mean(xPhys(:)), change, gtxt);
  %% REAL-TIME MULTI-PANEL VIEW (printed shape / design field / histories)
  figure(1); set(gcf,'Name','top88_group3 — live optimization','Color','w');
  colormap(gray);
  subplot(2,2,1); imagesc(1-xPhys); caxis([0 1]); axis equal; axis off;
    title(sprintf('printed shape x_{Phys}  (it %d)',loop));
  subplot(2,2,2); imagesc(1-x); caxis([0 1]); axis equal; axis off;
    title('design field x');
  subplot(2,2,3); plot(1:loop,objhist(1:loop),'b-','LineWidth',1.2); grid on;
    xlabel('iteration'); title(sprintf('objective: %.3f',cW));
  subplot(2,2,4); plot(1:loop,100*volhist(1:loop),'r-','LineWidth',1.2); grid on;
    xlabel('iteration'); title(sprintf('volume: %.1f%%',100*mean(xPhys(:))));
  drawnow;
  %% Heaviside beta-continuation (Stage 5+): sharpen gradually, up to 128
  if useHS && (P.beta < 128) && (loopbeta >= 40 || change <= 0.01)
    P.beta  = sqrt(2)*P.beta;
    P.denom = tanh(P.beta*eta)+tanh(P.beta*(1-eta));
    loopbeta = 0;  change = 1;                             % keep iterating after sharpening
    fprintf('  beta increased to %.3g\n', P.beta);
  end
end

%% ----------------------------------------------------------------------
%% FINAL "WHOLE MECHANISM" VIEW + CONVERGENCE + SUMMARY
%% ----------------------------------------------------------------------
% Figure 3: optimized bracket, bolt supports (blue), and every load case as
% a red arrow from the mount-hole centre (length ~ magnitude).
figure(3); clf; colormap(gray); set(gcf,'Position',[200 120 700 700]);
imagesc(1-xPhys); caxis([0 1]); axis equal; axis off; hold on;
[fr,fc] = ind2sub(size(Xnd),fixed_nodes);  plot(fc,fr,'b.','MarkerSize',9);
aL = 0.18*max(nelx,nely);
for i = 1:nLC
  ang = loadcases(i,1)*pi/180;  mag = loadcases(i,2);
  % screen y points downward (imagesc), so negate sin to draw the real direction
  quiver(xhole+0.5, yhole+0.5, aL*mag*cos(ang), -aL*mag*sin(ang), 0, ...
         'r','LineWidth',1.5,'MaxHeadSize',0.6);
end
xlim([-0.10*nelx, 1.10*nelx]); ylim([-0.10*nely, 1.10*nely]);
title('Final bracket: red = load cases, blue = bolt supports'); hold off; drawnow;

% Figure 4: convergence history
figure(4); clf;
subplot(2,1,1); plot(1:loop,objhist(1:loop),'b-','LineWidth',1.2); grid on;
  xlabel('iteration'); ylabel('weighted compliance'); title('Objective history');
subplot(2,1,2); plot(1:loop,100*volhist(1:loop),'r-','LineWidth',1.2); grid on;
  xlabel('iteration'); ylabel('volume [%]'); title('Volume history'); drawnow;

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
