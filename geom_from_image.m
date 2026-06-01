function G = geom_from_image(imgfile, nelx, nely, verbose)
% GEOM_FROM_IMAGE  Build topology-optimization geometry masks straight from a
% reference SKETCH (so the geometry is *drawn*, not tuned with fractions).
% Used by top88_group3.m when a geomimg is supplied.
%
% Expected sketch style (exactly like "Target geometry.png"):
%   * GREY fill          -> design region (material can live here)
%   * WHITE              -> void  (the cut-outs / notch and everything around)
%   * BLACK circle rings -> bolt holes  (passive void + fixed supports)
%   * WHITE disk         -> mount/load hole (passive void + solid ring + load)
% Thin black lines (arrow, dashed domain box, notch outline) are ignored.
%
% Returns a struct G with element-grid masks (nely x nelx) and hole lists in
% element-index coords (x = column, y = row, matching imagesc / Xel,Yel):
%   G.void  G.ring  G.boltholes[cx cy r]  G.xhole G.yhole G.rinhole G.routhole
%
% Requires the Image Processing Toolbox (imread/imresize/rgb2gray/imfindcircles).

if nargin < 4, verbose = 1; end

%% ---- TUNABLES (only touch if detection is off in the debug figure) ----
matThresh  = 0.70;   % pixels darker than this (incl. grey fill) = "not white"
ringDark   = 0.35;   % pixels darker than this = black ink (ring / arrow)
rminFrac   = 0.015;  % min hole radius, as a fraction of image width
rmaxFrac   = 0.060;  % max hole radius, as a fraction of image width
sensit     = 0.93;   % imfindcircles sensitivity (raise toward 1 if holes missed)
brightInt  = 0.60;   % a circle whose interior mean > this is the WHITE load hole

%% ---- read image, work at native resolution for clean circle detection -
rgb = im2double(imread(imgfile));
if size(rgb,3) == 1, rgb = repmat(rgb,1,1,3); end
I = rgb2gray(rgb);                 % 0 (black) .. 1 (white)
[H, W] = size(I);
rmin = max(5, round(rminFrac*W));
rmax = round(rmaxFrac*W);

%% ---- material silhouette: grey fill, holes filled, thin lines removed --
BW = I < matThresh;                          % grey fill + all black ink
BW = imfill(BW, 'holes');                    % close ring interiors + load disk
BW = imopen(BW, strel('disk', max(1,round(0.004*W))));  % drop arrow/dashed/notch lines
BW = bwareafilt(BW, 1);                      % keep the single largest blob = bracket
matmask = BW;                                % TRUE = design region (material)

%% ---- find all circular holes (both polarities), then classify ---------
[cD, rD] = imfindcircles(I,[rmin rmax],'ObjectPolarity','dark','Sensitivity',sensit);
[cB, rB] = imfindcircles(I,[rmin rmax],'ObjectPolarity','bright','Sensitivity',sensit);
cen = [cD; cB];  rad = [rD; rB];
keep = dedupe(cen, rad);                     % drop near-duplicate detections
cen = cen(keep,:); rad = rad(keep);

% keep only circles whose centre lies inside the bracket
inside = false(numel(rad),1);
for i = 1:numel(rad)
  c = round(cen(i,:));
  if c(2)>=1 && c(2)<=H && c(1)>=1 && c(1)<=W, inside(i) = matmask(c(2),c(1)); end
end
cen = cen(inside,:); rad = rad(inside);

% classify each circle: bright interior = LOAD hole, else = BOLT hole
isLoad = false(numel(rad),1);
for i = 1:numel(rad)
  isLoad(i) = interiorMean(I, cen(i,:), 0.5*rad(i)) > brightInt;
end
if ~any(isLoad)        % fallback: the lowest-left circle is the load hole
  [~,k] = min(cen(:,1) - cen(:,2)); isLoad(k) = true;
end
loadIdx = find(isLoad, 1);
xhole = cen(loadIdx,1); yhole = cen(loadIdx,2); rload = rad(loadIdx);
bolt_xyr = [cen(~isLoad,:), rad(~isLoad)];
[~,o] = sort(bolt_xyr(:,1)); bolt_xyr = bolt_xyr(o,:);   % left-to-right

if verbose
  fprintf('geom_from_image: image %dx%d px, found %d bolt hole(s) + 1 load hole.\n', ...
          W, H, size(bolt_xyr,1));
  fprintf('  Recommended mesh aspect nelx/nely ~ %.2f (you passed %d/%d = %.2f)\n', ...
          W/H, nelx, nely, nelx/nely);
end

%% ---- scale everything from pixels to the element grid -----------------
sx = nelx/W;  sy = nely/H;  sr = (sx+sy)/2;
boltholes = [bolt_xyr(:,1)*sx, bolt_xyr(:,2)*sy, bolt_xyr(:,3)*sr];
xhole = xhole*sx;  yhole = yhole*sy;
rinhole = rload*sr;  routhole = 1.5*rinhole;

matgrid = imresize(matmask, [nely nelx], 'nearest');   % design region on the grid

%% ---- assemble passive masks on the element-centre grid ----------------
[Xel, Yel] = meshgrid(1:nelx, 1:nely);
dL = sqrt((Xel-xhole).^2 + (Yel-yhole).^2);
hole_void = dL <= rinhole;
hole_ring = (dL > rinhole) & (dL <= routhole);
bolt_void = false(nely,nelx);
for b = 1:size(boltholes,1)
  bolt_void = bolt_void | (sqrt((Xel-boltholes(b,1)).^2 + (Yel-boltholes(b,2)).^2) <= boltholes(b,3));
end

G.void      = ~matgrid | hole_void | bolt_void;   % white background + holes = void
G.ring      = hole_ring & matgrid;                % solid non-design ring
G.void      = G.void & ~G.ring;                   % ring wins over void where they meet
G.boltholes = boltholes;
G.xhole = xhole;  G.yhole = yhole;
G.rinhole = rinhole;  G.routhole = routhole;

%% ---- optional debug figure: check detection on the ORIGINAL image ------
if verbose
  figure(5); clf; imshow(I); hold on; th = linspace(0,2*pi,80);
  for b = 1:size(bolt_xyr,1)
    plot(bolt_xyr(b,1)+bolt_xyr(b,3)*cos(th), bolt_xyr(b,2)+bolt_xyr(b,3)*sin(th),'b-','LineWidth',2);
  end
  plot(cen(loadIdx,1)+rload*cos(th), cen(loadIdx,2)+rload*sin(th),'r-','LineWidth',2);
  title('geom\_from\_image detection: blue = bolt holes, red = load hole');
  hold off; drawnow;
end
end

%% ======================================================================
function keep = dedupe(cen, rad)
% mark circles to keep, dropping any that nearly coincide with an earlier one
n = numel(rad); keep = true(n,1);
for i = 1:n
  if ~keep(i), continue; end
  for j = i+1:n
    if keep(j) && norm(cen(i,:)-cen(j,:)) < 0.6*max(rad(i),rad(j)), keep(j) = false; end
  end
end
end

function m = interiorMean(I, c, r)
% mean brightness inside a disk of radius r centred at c = [x y]
[H,W] = size(I); r = max(1,r);
xs = max(1,floor(c(1)-r)):min(W,ceil(c(1)+r));
ys = max(1,floor(c(2)-r)):min(H,ceil(c(2)+r));
[XX,YY] = meshgrid(xs,ys);
mask = (XX-c(1)).^2 + (YY-c(2)).^2 <= r^2;
patch = I(ys,xs);
m = mean(patch(mask));
end
