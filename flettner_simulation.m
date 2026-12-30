function results = flettner_sim(mode)
%FLETTNER_SIM  2-D unsteady flow round a spinning (Flettner) cylinder, k-omega SST.
%   flettner_simulation          normal run (nc = 96, dt = 1 ms), all spin ratios
%   flettner_simulation('full')  fine run (nc = 240, dt = 0.5 ms), many hours
% Inputs follow flettner.java. No toolboxes and no COMSOL are needed.
% Method: finite volume, vorticity / stream function, body-fitted polar grid.
if nargin < 1, mode = 'quick'; end      % default finishes in about 2 h or less

%% Clear past calculations
clc;  close all;
evalin('base', 'clear');                 % empties the Workspace panel
old = {'results.mat','summary.csv','averages.csv','averages_every_0.5s.csv','averages_0_to_1s.csv','*.png'};
for i = 1:numel(old)                     % removes this script's old output files
    d = dir(fullfile('flettner_results', old{i}));
    for j = 1:numel(d), delete(fullfile('flettner_results', d(j).name)); end
end

%% Inputs (same values as flettner.java)
P.D = 0.06;  P.R = P.D/2;  P.U = 10;
P.rho = 1.204;
P.Re = 40000;                             % Reynolds number U*D/nu
P.mu = P.rho*P.U*P.D/P.Re;  P.nu = P.mu/P.rho;   % 1.806e-5 Pa*s (COMSOL file: 1.81e-5)
P.h1 = 0.03e-3;                  % first boundary-layer cell [m]
alphas = [0 1 2 3 3.5];          % spin ratio omega*R/U
tEnd = 1;  tOut = 0.01;          % COMSOL tlist = range(0,0.01,1)
P.tRamp = 0.1;                   % ramp of inlet speed and spin (flc2hs(t-0.05,0.05))

%% Settings that are specific to this solver
if strcmpi(mode,'quick'), nc = 96;  dt = 1e-3; g = 1.18;
else,                     nc = 240; dt = 5e-4; g = 1.10; end
P.Rinf = 0.6;                    % circular far field (half height of the COMSOL box)
P.Ti = 0.05;  P.Lt = 0.01;       % inlet turbulence intensity and length scale (assumed)
tAvg = 0.5;                      % time averages are taken over t >= tAvg
outdir = 'flettner_results';
if ~exist(outdir,'dir'), mkdir(outdir); end

G = makeGrid(P, nc, g);
fprintf('Re = %.0f,  grid %d x %d,  dt = %g s\n', P.U*P.D/P.nu, G.nt, G.nr, dt);
plotMesh(G, P, outdir);

results = struct([]);
for m = 1:numel(alphas)
    fprintf('\n--- alpha = %g (%d of %d) ---\n', alphas(m), m, numel(alphas));
    S = solveCase(alphas(m), P, G, dt, tEnd, tOut);
    k = S.t >= tAvg;
    S.CDm = mean(S.CD(k));  S.CLm = mean(S.CL(k));
    S.CDrms = std(S.CD(k)); S.CLrms = std(S.CL(k));
    S.St = strouhal(S.t(k), S.CL(k), P);
    if isempty(results), results = S; else, results(m) = S; end
    fprintf('alpha = %g : CD_avg = %.4f, CL_avg = %.4f (0 to %g s)\n', alphas(m), mean(S.CD), mean(S.CL), tEnd);
    plotFields(S, G, P, outdir);
    save(fullfile(outdir,'results.mat'), 'results', 'G', 'P');
end
plotSummary(results, P, outdir);

%% One average of CD and CL per alpha, over the whole simulation (0 to tEnd)
T = [[results.alpha]; arrayfun(@(s) mean(s.CD), results); arrayfun(@(s) mean(s.CL), results)];
fid = fopen(fullfile(outdir,'averages.csv'), 'w');
fprintf(fid, 'alpha,CD_avg,CL_avg\n');
fprintf(fid, '%g,%.4f,%.4f\n', T);
fclose(fid);
fprintf('\n  alpha     CD_avg     CL_avg\n');
fprintf('  %5g   %8.4f   %8.4f\n', T);
end

%% ------------------------------------------------------------------ grid
function G = makeGrid(P, nt, g)
G.nt = nt;  G.dth = 2*pi/nt;
G.th = (0:nt-1)'*G.dth;
r = P.R;  h = P.h1;
while r(end) < P.Rinf
    r(end+1) = r(end) + h;                                  %#ok<AGROW>
    h = min([h*g, 0.04, max(0.004, 0.08*(r(end)-P.R))]);    % fine near wake
end
r = r*1;  r(end) = P.Rinf;
if r(end)-r(end-1) < 0.5*(r(end-1)-r(end-2)), r(end-1) = []; end
G.r = r(:)';  G.nr = numel(r);
rf = 0.5*(G.r(1:end-1) + G.r(2:end));        % radial faces
rm = [G.r(1) rf];  rp = [rf G.r(end)];
G.rf = rf;
G.dr = diff(G.r);
G.drc = rp - rm;
G.V = repmat(0.5*(rp.^2 - rm.^2)*G.dth, nt, 1);
G.cr = repmat(rf*G.dth./G.dr, nt, 1);        % radial conductance (nt x nr-1)
G.ct = repmat(G.drc./(G.r*G.dth), nt, 1);    % circumferential (nt x nr)
N = nt*G.nr;  G.N = N;
id = reshape(1:N, nt, G.nr);  G.id = id;
G.rP = id(:,1:end-1);  G.rN = id(:,2:end);   % radial face neighbours
G.tP = id;             G.tN = circshift(id,-1,1);
G.L = faceMatrix(G, G.cr, -G.cr, G.ct, -G.ct);
G.L = -G.L;                                  % integral of Laplacian

% face fluxes as a linear map of psi (same formulae as in fluxes), and divergence
nr = G.nr;  It = speye(nt);  Ir = speye(nr);
Sp = circshift(It,-1,1);  Ath = 0.5*(It + Sp);          % (Sp*q)(i) = q(i+1)
Ar = 0.5*(Ir(1:end-1,:) + Ir(2:end,:));
Pc = kron(Ar, Ath);                                     % nodes -> corners
Mr = kron(speye(nr-1), It - circshift(It,1,1))*Pc;
Ext = [kron(Ir(1,:), It); Pc; kron(Ir(end,:), Ath)];
Id = speye(nr+1);
Mt = -kron(Id(2:end,:) - Id(1:end-1,:), It)*Ext;
G.Mf = [Mr; Mt];
nf = size(G.Mf,1);
G.Dv = sparse([G.rP(:); G.tP(:)], 1:nf, 1, N, nf) ...
     - sparse([G.rN(:); G.tN(:)], 1:nf, 1, N, nf);
[TH, RR] = ndgrid(G.th, G.r);
G.X = RR.*cos(TH);  G.Y = RR.*sin(TH);
end

function A = faceMatrix(G, aP, aN, bP, bN)
% Flux aP*phi_P + aN*phi_N leaving cell P and entering cell N (and b for theta)
p = [G.rP(:); G.tP(:)];  n = [G.rN(:); G.tN(:)];
cp = [aP(:); bP(:)];     cn = [aN(:); bN(:)];
A = sparse([p;p;n;n], [p;n;p;n], [cp;cn;-cp;-cn], G.N, G.N);
end

%% ---------------------------------------------------------------- solver
function S = solveCase(alpha, P, G, dt, tEnd, tOut)
nt = G.nt;  nr = G.nr;  N = G.N;  id = G.id;  R = P.R;
wall = id(:,1);  far = id(:,end);  inner = reshape(id(:,2:end-1),[],1);
inflow = cos(G.th) < 0;
farIn = far(inflow);  farOut = far(~inflow);  farOutNb = id(~inflow,end-1);
V = G.V(:);
I = speye(N);
dg = @(v) spdiags(v(:), 0, numel(v), numel(v));
isIn = zeros(N,1);  isIn(inner) = 1;
h = G.dr(1);

% constant blocks of the coupled [vorticity; stream function; psi_wall] system
% vorticity rows of wall nodes: second-order (Woods) wall relation with curvature
%   (2-h/R)*z_w + z_2 = -6*(psi_2-psi_w)/h^2 - 6*Om*R/h + 3*Om - 2*Om*h/R
Ww = sparse([wall; wall], [wall; id(:,2)], [(2-h/R)*ones(nt,1); ones(nt,1)], N, N);
Wp = sparse([wall; wall], [wall; id(:,2)], [-ones(nt,1); ones(nt,1)]*6/h^2, N, N);
% outer vorticity: zero on inflow, zero gradient on outflow
Wo = sparse([farIn; farOut; farOut], [farIn; farOut; farOutNb], ...
     [ones(numel(farIn),1); ones(numel(farOut),1); -ones(numel(farOut),1)], N, N);
% stream function rows
Bw = dg(isIn.*V);
Bp = dg(isIn)*G.L + sparse([wall; far], [wall; far], 1, N, N);
Bs = sparse(wall, 1, -1, N, 1);

% turbulence
kin = 1.5*(P.U*P.Ti)^2;  win = sqrt(kin)/(0.09^0.25*P.Lt);
y = repmat(G.r - R, nt, 1);  y(:,1) = h;
wWall = 60*P.nu/(0.075*h^2);
k = kin*ones(nt,nr);  w = max(win, 6*P.nu./(0.075*y.^2));  k(:,1) = 0;  w(:,1) = wWall;
nut = zeros(nt,nr);

zeta = zeros(N,1);  zeta_o = zeta;          % vorticity
psi = 0.01*P.U*reshape(G.Y - R^2*G.Y./(G.X.^2+G.Y.^2), [], 1);
psi_o = psi;

nStep = round(tEnd/dt);  every = round(tOut/dt);
S.alpha = alpha;
S.t = (1:nStep)'*dt;  S.CD = zeros(nStep,1);  S.CL = S.CD;
S.tField = (0:every:nStep)*dt;
tic
for n = 1:nStep
    t = n*dt;
    [f, df] = ramp(t, P.tRamp);
    Uin = P.U*(0.01 + 0.99*f);
    Om  = -alpha*P.U/R*f;                    % negative = clockwise
    dOm = -alpha*P.U/R*df;
    % short kick to start vortex shedding
    if t < 0.15, Om = Om + 0.1*P.U/R*sin(pi*t/0.15)^2;
                 dOm = dOm + 0.1*P.U/R*pi/0.15*sin(2*pi*t/0.15); end

    if n == 1, a0 = 1; z1 = zeta;            psiStar = psi;
    else,      a0 = 1.5; z1 = 2*zeta - 0.5*zeta_o; psiStar = 2*psi - psi_o;
    end
    [Fr, Ft] = fluxes(reshape(psiStar,nt,nr), G);
    if n == 1, zStar = zeta; else, zStar = 2*zeta - zeta_o; end
    [C, val] = convection(reshape(zStar,nt,nr), Fr, Ft, G);
    % Newton term: change of convection with the stream function (needed for stability)
    J = G.Dv*spdiags(val, 0, numel(val), numel(val))*G.Mf;
    % --- vorticity and stream function, solved together
    nuE = P.nu + nut(:);
    T = dg(a0*V/dt) + C - G.L*dg(nuE);
    rhsZ = V.*z1/dt + isIn.*(J*psiStar);
    rhsZ(wall) = -6*Om*R/h + 3*Om - 2*Om*h/R;
    rhsZ(far) = 0;
    isW = zeros(N,1);  isW(wall) = 1;
    A11 = dg(isIn)*T + Ww + Wo;
    A12 = dg(isW)*Wp + dg(isIn)*J;
    rhsP = zeros(N,1);  rhsP(far) = Uin*G.Y(:,end);
    % single-valued pressure: mean d(nu*vorticity)/dr at wall = R*dOmega/dt
    c1 = sparse(1, [wall; id(:,2)], [-nuE(wall); nuE(id(:,2))]/h/nt, 1, N);
    A = [A11,  A12, sparse(N,1);
         Bw,   Bp,  Bs;
         c1,   sparse(1,N), 0];
    % equilibrate: the rows/columns differ by many orders of magnitude
    b  = [rhsZ; rhsP; R*dOm];  M = numel(b);
    Dr = spdiags(1./full(max(abs(A),[],2)), 0, M, M);
    A  = Dr*A;
    Dc = spdiags(1./full(max(abs(A),[],1)).', 0, M, M);
    x  = Dc*((A*Dc) \ (Dr*b));
    zeta_o = zeta;  zeta = x(1:N);
    psi_o  = psi;   psi  = x(N+1:2*N);

    % --- forces from wall vorticity
    Z = reshape(zeta,nt,nr);
    tau  = P.mu*(Z(:,1) - 2*Om);
    dpdt = R*P.mu*(Z(:,2) - Z(:,1))/h - P.rho*R^2*dOm;
    q = 0.5*P.rho*P.U^2*P.D;
    S.CD(n) =  R*G.dth*sum((dpdt - tau).*sin(G.th))/q;
    S.CL(n) =  R*G.dth*sum((tau - dpdt).*cos(G.th))/q;

    % --- k-omega SST
    [Fr, Ft] = fluxes(reshape(psi,nt,nr), G);
    C = faceMatrix(G, max(Fr,0), min(Fr,0), max(Ft,0), min(Ft,0));
    [k, w, nut] = sstStep(k, w, nut, reshape(psi,nt,nr), C, Om, G, P, y, dt, ...
                          kin, win, wWall, inflow);

    if any(~isfinite(x)), error('Solution diverged at t = %g s; reduce dt.', t); end
    if mod(n, round(0.05/dt)) == 0
        fprintf('t = %.2f s   CD = %6.3f   CL = %6.3f   (%.0f s elapsed)\n', ...
                t, S.CD(n), S.CL(n), toc);
    end
end
S.psi = reshape(psi,nt,nr);  S.zeta = reshape(zeta,nt,nr);
S.nut = nut;  S.Om = Om;
[S.ur, S.ut] = velocity(S.psi, Om, G, P);
p = cumsum(dpdt)*G.dth;
q = 0.5*P.rho*P.U^2;
S.Cp = (p - max(p))/q + 1;                  % referenced to maximum (stagnation) = 1
S.yplus = sqrt(abs(tau)/P.rho)*h/P.nu;
end

function [f, df] = ramp(t, T)
s = min(max(t/T,0),1);
f  = s^3*(10 - 15*s + 6*s^2);
df = 30*s^2*(1-s)^2/T;
end

function [Fr, Ft] = fluxes(psi, G)
% face volume fluxes from corner values of psi (discretely divergence free)
pc = 0.5*(psi(:,1:end-1) + psi(:,2:end));
pc = 0.5*(pc + circshift(pc,-1,1));          % corners (i+1/2, j+1/2)
Fr = pc - circshift(pc,1,1);
ext = [psi(:,1), pc, 0.5*(psi(:,end) + circshift(psi(:,end),-1,1))];
Ft = -diff(ext,1,2);
end

function [C, val] = convection(q, Fr, Ft, G)
% implicit second-order (van Leer limited) convection matrix
% face value = (1-b)*upwind + b*downwind, with b in [0,1] from the last field
blend = @(a,d) min((a.*d > 0).*a./(a + d + (a.*d <= 0)), 0.5);  % cap: stable
d = diff(q,1,2);  z = zeros(G.nt,1);
br = (Fr>=0).*blend([z, d(:,1:end-1)], d) + (Fr<0).*blend([d(:,2:end), z], d);
e = circshift(q,-1,1) - q;
bt = (Ft>=0).*blend(circshift(e,1,1), e) + (Ft<0).*blend(circshift(e,-1,1), e);
wr = (Fr>=0).*(1-br) + (Fr<0).*br;          % weight of cell P
wt = (Ft>=0).*(1-bt) + (Ft<0).*bt;
C = faceMatrix(G, Fr.*wr, Fr.*(1-wr), Ft.*wt, Ft.*(1-wt));
qr = wr.*q(:,1:end-1) + (1-wr).*q(:,2:end);      % face values
qt = wt.*q + (1-wt).*circshift(q,-1,1);
val = [qr(:); qt(:)];
end

function [ur, ut] = velocity(psi, Om, G, P)
ur = (circshift(psi,-1,1) - circshift(psi,1,1))/(2*G.dth) ./ repmat(G.r,G.nt,1);
ut = -ddr(psi, G);
ur(:,1) = 0;  ut(:,1) = Om*P.R;
end

function d = ddr(q, G)
h = G.dr;  a = h(1:end-1);  b = h(2:end);
d = zeros(size(q));
d(:,2:end-1) = (q(:,3:end).*a.^2 - q(:,1:end-2).*b.^2 + q(:,2:end-1).*(b.^2 - a.^2)) ...
               ./ (a.*b.*(a+b));
d(:,1)   = (q(:,2) - q(:,1))/h(1);
d(:,end) = (q(:,end) - q(:,end-1))/h(end);
end

function [k, w, nut] = sstStep(k, w, nut, psi, C, Om, G, P, y, dt, kin, win, wWall, inflow)
nt = G.nt;  N = G.N;  nu = P.nu;  bs = 0.09;  a1 = 0.31;
r = repmat(G.r,nt,1);
dth = @(q) (circshift(q,-1,1) - circshift(q,1,1))/(2*G.dth);
[ur, ut] = velocity(psi, Om, G, P);
Srr = ddr(ur,G);
Stt = (dth(ut) + ur)./r;
Srt = (ddr(ut,G) - ut./r + dth(ur)./r);
S = sqrt(2*(Srr.^2 + Stt.^2) + Srt.^2);

gradkw = ddr(k,G).*ddr(w,G) + dth(k).*dth(w)./r.^2;
CD = max(2*0.856*gradkw./w, 1e-10);
arg1 = min(max(sqrt(k)./(bs*w.*y), 500*nu./(y.^2.*w)), 4*0.856*k./(CD.*y.^2));
F1 = tanh(arg1.^4);
F2 = tanh(max(2*sqrt(k)./(bs*w.*y), 500*nu./(y.^2.*w)).^2);
blend = @(a,b) F1*a + (1-F1)*b;
sk = blend(0.85,1);  sw = blend(0.5,0.856);
beta = blend(0.075,0.0828);  gam = blend(5/9,0.44);
nt_ = max(nut, 1e-12);
Pk = min(nut.*S.^2, 10*bs*k.*w);

V = G.V(:);  id = G.id;
far = id(:,end);  farIn = far(inflow);  farOut = far(~inflow);  nb = id(~inflow,end-1);
inner = reshape(id(:,2:end-1),[],1);
free = zeros(N,1);  free(inner) = 1;
bc = sparse([id(:,1); farIn; farOut; farOut], [id(:,1); farIn; farOut; nb], ...
     [ones(nt+numel(farIn)+numel(farOut),1); -ones(numel(farOut),1)], N, N);
dg = @(v) spdiags(v(:), 0, N, N);

T = struct('G',G, 'nut',nut, 'nu',nu, 'dt',dt, 'free',free, 'bc',bc, 'C',C, ...
           'farIn',farIn, 'farOut',farOut);
kNew = transport(T, k, sk, Pk, bs*w, 0, kin);
wSrc = gam.*Pk./nt_ .* (nut > 1e-9) + gam.*S.^2 .* (nut <= 1e-9) ...
       + max((1-F1).*2*0.856.*gradkw./w, 0);
wSink = beta.*w + max(-(1-F1).*2*0.856.*gradkw./w.^2, 0);
w = max(transport(T, w, sw, wSrc, wSink, wWall, win), 1);
k = max(kNew, 1e-10);
nut = a1*k./max(a1*w, S.*F2);
nut(:,1) = 0;
end

function phi = transport(T, old, sig, src, sink, wallVal, inVal)
% one implicit step of a turbulence transport equation
G = T.G;  N = G.N;  V = G.V(:);
D = T.nu + sig.*T.nut;
cr = G.cr.*0.5.*(D(:,1:end-1) + D(:,2:end));
ct = G.ct.*0.5.*(D + circshift(D,-1,1));
L = faceMatrix(G, cr, -cr, ct, -ct);
A = spdiags(T.free,0,N,N)*(spdiags(V/T.dt + V.*sink(:),0,N,N) + T.C + L) + T.bc;
b = V.*(old(:)/T.dt + src(:));
b(G.id(:,1)) = wallVal;  b(T.farIn) = inVal;  b(T.farOut) = 0;
phi = reshape(max(A\b, 0), size(old));
end

%% -------------------------------------------------------------- plotting
function St = strouhal(t, cl, P)
x = cl - mean(cl);  n = numel(x);  dt = t(2) - t(1);
St = NaN;
if std(x) < 0.01, return, end
nf = 2^nextpow2(8*n);
A = abs(fft(x.*(0.5 - 0.5*cos(2*pi*(0:n-1)'/(n-1))), nf));
f = (0:nf/2)'/(nf*dt);  A = A(1:nf/2+1);  A(f < 4) = 0;
[~, i] = max(A);
St = f(i)*P.D/P.U;
end

function savePlot(fig, outdir, name)
print(fig, fullfile(outdir, [name '.png']), '-dpng', '-r150');
end

function plotMesh(G, P, outdir)
f = figure('Name','Mesh','Color','w');
c = [1:G.nt 1];
for k = 1:2
    subplot(1,2,k)
    plot(G.X(c,:), G.Y(c,:), 'k', G.X(c,:)', G.Y(c,:)', 'k', 'LineWidth', 0.25)
    axis equal
    if k == 1, axis(P.Rinf*[-1 1 -1 1]); title('Whole domain')
    else,      axis(1.5*P.R*[-1 1 -1 1]); title('Near the cylinder'), end
    xlabel('x [m]'), ylabel('y [m]')
end
savePlot(f, outdir, 'mesh');
end

function plotFields(S, G, P, outdir)
c = [1:G.nt 1];  X = G.X(c,:);  Y = G.Y(c,:);
f = figure('Name', sprintf('alpha = %g', S.alpha), 'Color','w', ...
           'Position', [50 50 1100 750]);
speed = hypot(S.ur, S.ut);
data = {speed(c,:)/P.U, S.zeta(c,:)*P.D/P.U, S.psi(c,:), S.nut(c,:)/P.nu};
name = {'Velocity |u|/U', 'Vorticity \omega D/U (clipped)', ...
        'Streamlines', 'Eddy viscosity \nu_t/\nu'};
lim = P.D*[-2 6 -2.5 2.5];
for k = 1:4
    subplot(2,2,k), hold on
    if k == 3
        lev = linspace(-4, 4, 61)*P.U*P.D;
        contour(X, Y, data{k}, lev, 'b');
    else
        pcolor(X, Y, data{k}); shading interp; colorbar
        if k == 2, caxis([-8 8]); end
    end
    a = linspace(0, 2*pi, 100);
    fill(P.R*cos(a), P.R*sin(a), [0.6 0.6 0.6]);
    axis equal, axis(lim), box on
    title(sprintf('%s,  \\alpha = %g', name{k}, S.alpha))
    xlabel('x [m]'), ylabel('y [m]')
end
savePlot(f, outdir, sprintf('fields_alpha_%g', S.alpha));
drawnow
end

function plotSummary(res, P, outdir)
a = [res.alpha];  leg = arrayfun(@(x) sprintf('\\alpha = %g', x), a, 'UniformOutput', false);
f = figure('Name','Force histories','Color','w','Position',[80 80 900 650]);
for k = 1:2
    subplot(2,1,k), hold on, grid on, box on
    for m = 1:numel(res)
        if k == 1, plot(res(m).t, res(m).CD); else, plot(res(m).t, res(m).CL); end
    end
    xlabel('t [s]')
    if k == 1, ylabel('C_D'), ylim([-1 3]), else, ylabel('C_L'), end
    legend(leg, 'Location', 'eastoutside')
end
savePlot(f, outdir, 'force_histories');

CL = [res.CLm];  CD = [res.CDm];
f = figure('Name','Performance','Color','w','Position',[100 100 900 650]);
subplot(2,2,1), errorbar(a, CL, [res.CLrms], 'o-'), grid on, xlabel('\alpha'), ylabel('mean C_L')
subplot(2,2,2), errorbar(a, CD, [res.CDrms], 's-'), grid on, xlabel('\alpha'), ylabel('mean C_D')
subplot(2,2,3), plot(a, CL./CD, 'd-'), grid on, xlabel('\alpha'), ylabel('C_L / C_D')
subplot(2,2,4), plot(CD, CL, 'o-'), grid on, xlabel('C_D'), ylabel('C_L'), title('Polar')
savePlot(f, outdir, 'performance');

f = figure('Name','Surface','Color','w');
for k = 1:2
    subplot(2,1,k), hold on, grid on, box on
    for m = 1:numel(res)
        th = (0:numel(res(m).Cp)-1)'*360/numel(res(m).Cp);
        if k == 1, plot(th, res(m).Cp); else, plot(th, res(m).yplus); end
    end
    xlim([0 360]), xlabel('\theta [deg]  (0 = downstream, 90 = top)')
    if k == 1, ylabel('C_p (final time)'), else, ylabel('y^+'), end
    legend(leg, 'Location', 'eastoutside')
end
savePlot(f, outdir, 'surface');

q = 0.5*P.rho*P.U^2*P.D;
rpm = a*P.U/P.R*60/(2*pi);
M = [a; rpm; CL; CD; CL./CD; CL*q; CD*q; [res.St]]';
fid = fopen(fullfile(outdir,'summary.csv'), 'w');
hdr = 'alpha,rpm,CL,CD,L_over_D,lift_N_per_m,drag_N_per_m,Strouhal';
fprintf(fid, '%s\n', hdr);
fprintf(fid, '%g,%.0f,%.4f,%.4f,%.3f,%.4f,%.4f,%.3f\n', M');
fclose(fid);
fprintf('\n%s\n', hdr);
fprintf('%g,%.0f,%.4f,%.4f,%.3f,%.4f,%.4f,%.3f\n', M');
end