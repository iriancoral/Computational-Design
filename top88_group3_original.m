function top88(nelx,nely,volfrac,penal,rmin,ft)
%% MATERIAL PROPERTIES
E0 = 1;
Emin = 1e-9;
nu = 0.3;
%% PREPARE FINITE ELEMENT ANALYSIS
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
% DEFINE LOADS AND SUPPORTS (FIXED RIGHT EDGE BRACKET)
U = zeros(2*(nely+1)*(nelx+1),1);
% Find nodes on the right edge (last column) that fall in the solid section between top and bottom voids
right_nodes = nodenrs(floor(0.25*nely)+1:ceil(0.80*nely), end);
fixeddofs = [2*right_nodes-1; 2*right_nodes]; % Fixed completely in both X and Y directions
alldofs = [1:2*(nely+1)*(nelx+1)];
freedofs = setdiff(alldofs,fixeddofs);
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
%% This part we've added ourselves (non-design void regions)
xhole = 0.20*nelx; yhole = 0.72*nely; %coordinates of hole
rinhole = 0.06 * nelx; routhole = 0.09*nelx; % radius of hole and outer radius for ring around it
[Xel, Yel] = meshgrid(1:nelx, 1:nely); %X-Y grid
Xel = Xel - 0.5; Yel = Yel - 0.5; %coordinates of all element centers
dhole = sqrt((Xel - xhole).^2 + (Yel - yhole).^2); %distance of element center to hole
hole_void = (dhole <= rinhole); %coordinates of hole region
hole_ringmat = (dhole>rinhole) & (dhole <= routhole); %coordinates of ring region
% Void upper left triangle
a_topl = 0.35*nelx; b_left = 0.65*nely;
topleft_void = (Xel/ a_topl + Yel/ b_left <=1);
% Void upper right triangle
a_topr = 0.25*nelx; b_right = 0.25*nely;
topright_void = ((nelx - Xel) / a_topr + Yel / b_right <= 1);
% Void lower left triangle
x_left = 0.18 * nelx;   %left lower corner
w_bot_left   = 0.27 * nelx;   %width
h_outer_bot  = 0.45 * nely;   %height
botleft_void = (Xel >= x_left) & (Xel <= x_left + w_bot_left) & ...
               (((x_left + w_bot_left) - Xel) / w_bot_left + (nely - Yel) / h_outer_bot <= 1);
% Void middle square
w_rect = 0.27*nelx; x_rect = x_left+w_bot_left;
bot_rect_void = (Xel >= x_rect) & (Xel <= x_rect + w_rect) & ...
                ((nely - Yel) <= h_outer_bot);
% Void right square
h_bot_right = 0.20*nely; x_rect2 = x_rect+w_rect;
bot_rect2_void = (Xel >= x_rect2) & (Xel <= nelx) & ...
                 ((nely - Yel) <= h_bot_right);
% Void lower right triangle
y_bot = h_outer_bot - h_bot_right; %
w_bot_right = nelx - x_rect2;      % 
X_local = Xel - x_rect2;
Y_local = (nely - h_bot_right) - Yel; %
bot_right_void = (Xel >= x_rect2) & (Xel <= nelx) & ...
                (Y_local >= 0) & ...
                (X_local / w_bot_right + Y_local / y_bot <= 1);
total_void = hole_void | topleft_void | topright_void | botleft_void | bot_rect_void | bot_rect2_void | bot_right_void;
%% Adding single distributed load along ring around hole (added this ourselves)
[Xnd, Ynd] = meshgrid(0:nelx, 0:nely); %coordinates of all nodes
dhole_nodes = sqrt((Xnd - xhole).^2 + (Ynd - yhole).^2); %distance of all nodes to hole center 
load_nodes = find(abs(dhole_nodes - rinhole) <= 1.0); %set of all nodes to inside ring around hole
num_ln = numel(load_nodes); %
F = sparse(2*(nely+1)*(nelx+1), 1); %initialize empty force vector
F(2*load_nodes) = -1.0 / num_ln; %apply distributed downward force at nodes in ring around hole
%% INITIALIZE ITERATION
x = repmat(volfrac,nely,nelx);
x(total_void) = 0; x(hole_ringmat) = 1; %hole and ring start as full void and solid, respectively
xPhys = x;
loop = 0;
change = 1;
%% START ITERATION
while change > 0.01
  loop = loop + 1;
  %% FE-ANALYSIS
  sK = reshape(KE(:)*(Emin+xPhys(:)'.^penal*(E0-Emin)),64*nelx*nely,1);
  K = sparse(iK,jK,sK); K = (K+K')/2;
  U(freedofs) = K(freedofs,freedofs)\F(freedofs);
  %% OBJECTIVE FUNCTION AND SENSITIVITY ANALYSIS
  ce = reshape(sum((U(edofMat)*KE).*U(edofMat),2),nely,nelx);
  c = sum(sum((Emin+xPhys.^penal*(E0-Emin)).*ce));
  dc = -penal*(E0-Emin)*xPhys.^(penal-1).*ce;
  dc(total_void | hole_ringmat) = 0; %at hole location, sensitivity should not be taken into account (added this)
  dv = ones(nely,nelx);
  %% FILTERING/MODIFICATION OF SENSITIVITIES
  if ft == 1
    dc(:) = H*(x(:).*dc(:))./Hs./max(1e-3,x(:));
  elseif ft == 2
    dc(:) = H*(dc(:)./Hs);
    dv(:) = H*(dv(:)./Hs);
  end
  %% OPTIMALITY CRITERIA UPDATE OF DESIGN VARIABLES AND PHYSICAL DENSITIES
  l1 = 0; l2 = 1e9; move = 0.2;
  while (l2-l1)/(l1+l2) > 1e-3
    lmid = 0.5*(l2+l1);
    xnew = max(0,max(x-move,min(1,min(x+move,x.*sqrt(max(0,-dc./dv/lmid))))));
    xnew(hole_void) = 0; xnew(hole_ringmat) = 1; %added, makes sure density filter doesnt blur hole and ring
    if ft == 1
      xPhys = xnew;
    elseif ft == 2
      xPhys(:) = (H*xnew(:))./Hs;
    end
    xPhys(total_void) = 0; xPhys(hole_ringmat) = 1; %added this
    if sum(xPhys(:)) > volfrac*nelx*nely, l1 = lmid; else l2 = lmid; end
  end
  change = max(abs(xnew(:)-x(:)));
  x = xnew;
  %% PRINT RESULTS
  fprintf(' It.:%5i Obj.:%11.4f Vol.:%7.3f ch.:%7.3f\n',loop,c, ...
    mean(xPhys(:)),change);
  %% PLOT DENSITIES
  colormap(gray); imagesc(1-xPhys); caxis([0 1]); axis equal; axis off; drawnow;
end

% Use line below in command window to run code
% top88(120,120,0.7,3,2,2) 