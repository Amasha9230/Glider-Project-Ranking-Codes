% GLIDER_CLEAR (same calculation as glider_vlm, clearer output)  Independent vortex-lattice analysis of the 400 mm glider.
% Needs ag14.dat (Selig format) in the same folder. No toolboxes.
% Viscous drag (optional): put XFLR5/XFoil Type 1 polar .txt files in
% polars_wing/ (AG14) and polars_tail/ (HT12). Without them only induced
% drag is computed and L/D is NOT comparable with flow5.
% Axes: x aft, y right, z up. x = 0 is the wing ROOT leading edge.
function glider_clear(planform)
  % planform: 'straightLE' = wing as in the flow5 model (default), 'middle' = report/CAD wing
  if nargin < 1, planform = 'straightLE'; end   % same wing as the flow5 model
  % ---- 1. INPUTS ----
  % rho: air density (kg/m^3), nu: kinematic viscosity (m^2/s),
  % m: mass (kg), g: gravity (m/s^2), V: cruise speed (m/s)
  G.rho = 1.225;  G.nu = 1.48e-5;  G.m = 0.035;  G.g = 9.81;  G.V = 6.0;
  % Wing: span b, root chord cr, tip chord ct (m), dihedral dih (deg)
  b = 0.400;  cr = 0.0713;  ct = 0.65*cr;  dih = 4;
  % Reference wing area and mean aerodynamic chord (taper 0.65)
  S = b*(cr+ct)/2;
  mac = 2/3*cr*(1+0.65+0.65^2)/1.65;
  it = -1.5;                      % tail incidence used in the flow5 model (deg)

  % ---- 2. GEOMETRY ----
  % The wing uses the AG14 camber line; the HT12 tail is symmetric (flat).
  % Each surface is divided into small panels.
  cam = camberLine('ag14.dat');
  flat = @(x) zeros(size(x));
  P = emptyPanels();
  % surface(P, rootLE, tipLE, rootChord, tipChord, incidence, camber, nx, ny, id)
  zt = (b/2)*tand(dih);
  xt = (cr-ct)/2;                 % tip leading-edge offset, middle taper
  if strcmp(planform, 'straightLE'), xt = 0; end
  xLEmac = xt*(1+2*0.65)/(3*(1+0.65));   % MAC leading edge from root LE
  % Order: left wing, right wing, horizontal tail, fin.
  % Last three numbers: chordwise panels, spanwise panels, surface ID
  % (1 = wing, 2 = tail, 3 = fin)
  P = surfacep(P, [xt -b/2 zt], [0 0 0],     ct, cr, 0, cam, 6, 20, 1);
  P = surfacep(P, [0 0 0],      [xt b/2 zt], cr, ct, 0, cam, 6, 20, 1);
  P = surfacep(P, [0.21 -0.0569 0.025], [0.21 0.0569 0.025], 0.0325, 0.0325, it, flat, 4, 16, 2);
  P = surfacep(P, [0.21 0 0.025], [0.2199 0 0.077], 0.0394, 0.0296, 0, flat, 4, 8, 3);

  % ---- 3. INFLUENCE MATRIX AND POLARS ----
  % A holds the velocity that each horseshoe vortex causes at each panel.
  A = influence(P);
  polW = readPolars('polars_wing');  polT = readPolars('polars_tail');
  viscous = ~isempty(polW) && ~isempty(polT);

  % ---- 4. ANGLE OF ATTACK SWEEP ----
  % CL: lift, CDi: induced drag, CDv: profile drag, CM0: pitching moment
  alpha = -2:0.5:9;  n = numel(alpha);
  CL = zeros(1,n); CDi = CL; CDv = CL; CM0 = CL;   % CM0 = moment about x = 0
  for k = 1:n
    [F, M, Fp] = solve(P, A, alpha(k), 0, G.V, G.rho);
    a = alpha(k);  q = 0.5*G.rho*G.V^2;
    CL(k)  = dot(F, [-sind(a) 0 cosd(a)])/(q*S);
    CDi(k) = dot(F, [ cosd(a) 0 sind(a)])/(q*S);
    CM0(k) = M(2)/(q*S*mac);
    if viscous
      CDv(k) = profileDrag(P, Fp, a, G, polW, polT)/S;
    end
  end
  CD = CDi + CDv;

  % ---- 5. NEUTRAL POINT, STATIC MARGIN AND TRIM ----
  % Neutral point from the linear range
  r = alpha >= -1 & alpha <= 5;
  pL = polyfit(alpha(r), CL(r), 1);  pM = polyfit(alpha(r), CM0(r), 1);
  xNP = -pM(1)/pL(1)*mac;                        % from root LE
  % CG positions to test, measured in metres from the wing root LE
  cg = [0.015, xLEmac+0.02417, 0.02417];
  Cma = [NaN NaN];  aTrim = Cma;  clTrim = Cma;  vTrim = Cma;
  for j = 1:2                     % 1 = CG used in flow5, 2 = report target CG
    % Move the pitching moment to this CG position
    Cm = CM0 + CL*cg(j)/mac;
    p = polyfit(alpha(r), Cm(r), 1);  Cma(j) = p(1);
    % Trim is where Cm crosses zero
    i = find(Cm(1:end-1).*Cm(2:end) <= 0, 1);
    if ~isempty(i)
      aTrim(j)  = alpha(i) + 0.5*Cm(i)/(Cm(i)-Cm(i+1));
      clTrim(j) = interp1(alpha, CL, aTrim(j));
      vTrim(j)  = sqrt(2*G.m*G.g/(G.rho*S*clTrim(j)));
    end
  end

  % ---- 6. PEAK GLIDE RATIO ----
  [ld, i] = max(CL./max(CD, eps));

  % ---- 7. YAW STABILITY ----
  % Directional stability (same sign convention as flow5 body axes: stable < 0)
  Cn = zeros(1,2);  beta = [-4 4];
  for k = 1:2
    [F, M] = solve(P, A, 1.5, beta(k), G.V, G.rho);
    Mcg = M(3) - cg(1)*F(2);
    Cn(k) = Mcg/(0.5*G.rho*G.V^2*S*b);
  end
  Cnb = diff(Cn)/diff(beta);

  % ---- PRINTED RESULTS ----
  % The flow5 numbers are copied from the report. They are only printed for
  % comparison and are NOT used anywhere in the calculation.
  fprintf('\n============ GLIDER ANALYSIS (wing: %s) ============\n', planform);
  fprintf('\n%-34s %9s %9s %8s\n', 'Quantity', 'MATLAB', 'flow5', 'Diff');
  row('Lift slope (per deg)',        pL(1),     0.0853,    '%9.4f');
  row('Pitch stability Cma (per deg)', Cma(1),  -0.0208,   '%9.4f');
  row('Yaw stability Cnb (per deg)', Cnb,       -0.002204, '%9.4f');
  row('Trim angle (deg)',            aTrim(1),  1.553,     '%9.2f');
  row('Trim lift coefficient CL',    clTrim(1), 0.274,     '%9.3f');
  row('Trim glide speed (m/s)',      vTrim(1),  9.32,      '%9.2f');
  fprintf('\nStability: pitch %s, yaw %s\n', verdict(Cma(1)), verdict(Cnb));
  fprintf('\nAt the report target CG (24.17 mm behind MAC leading edge):\n');
  fprintf('  Static margin %.1f %%, trim angle %.2f deg, glide speed %.2f m/s\n', ...
          100*(xNP-cg(2))/mac, aTrim(2), vTrim(2));
  if viscous
    fprintf('\nPeak glide ratio L/D = %.2f at %.1f deg (flow5: 11.16)\n', ld, alpha(i));
  else
    fprintf('\nGlide ratio not calculated (no XFLR5 polar files).\n');
  end

  % ---- 8. PLOTS AND CSV FILE ----
  figure;
  subplot(1,3,1); plot(alpha, CL, 'o-'); grid on; xlabel('\alpha (deg)'); ylabel('C_L'); title('Lift');
  subplot(1,3,2); plot(alpha, CM0 + CL*cg(1)/mac, 'o-'); grid on; xlabel('\alpha (deg)'); ylabel('C_m (CG 15 mm)'); title('Pitch stability');
  subplot(1,3,3); plot(alpha, CD, 'o-'); grid on; xlabel('\alpha (deg)');
  if viscous, ylabel('C_D'); title('Total drag'); else, ylabel('C_{Di}'); title('Induced drag only'); end
  T = [alpha' CL' CDi' CD' (CM0 + CL*cg(1)/mac)'];
  fid = fopen(['vlm_results_' planform '.csv'],'w');
  fprintf(fid, 'alpha,CL,CDi,CD,Cm_cg15\n');  fprintf(fid, '%.2f,%.5f,%.5f,%.5f,%.5f\n', T');
  fclose(fid);
end

% Reads the airfoil .dat file and returns the camber line
% (midway between the upper and lower surfaces)
% Prints one line of the comparison table
function row(label, mine, ref, f)
  fprintf(['%-34s ' f ' ' f ' %7.0f%%\n'], label, mine, ref, 100*abs(mine-ref)/abs(ref));
end

% A negative slope means the glider corrects itself
function t = verdict(slope)
  if slope < 0, t = 'STABLE'; else, t = 'UNSTABLE'; end
end

function cam = camberLine(file)
  fid = fopen(file);  if fid < 0, error('Put %s in this folder.', file); end
  fgetl(fid);  d = fscanf(fid, '%f', [2 Inf])';  fclose(fid);
  [~, i] = min(d(:,1));
  up = flipud(d(1:i,:));  lo = d(i:end,:);
  [xu, iu] = unique(up(:,1));  [xl, il] = unique(lo(:,1));
  x = linspace(0, 1, 201);
  z = (interp1(xu, up(iu,2), x, 'linear', 'extrap') + interp1(xl, lo(il,2), x, 'linear', 'extrap'))/2;
  cam = @(s) interp1(x, z, s);
end

% Panel data: a, b = ends of the bound vortex, cp = control point,
% n = surface normal, strip = spanwise strip number, c = chord, ds = width
function P = emptyPanels()
  P = struct('a',zeros(0,3), 'b',zeros(0,3), 'cp',zeros(0,3), 'n',zeros(0,3), ...
             'id',zeros(0,1), 'strip',zeros(0,1), 'c',zeros(0,1), 'ds',zeros(0,1));
end

% Splits one surface into panels. The bound vortex is at 1/4 of each
% panel and the control point is at 3/4.
function P = surfacep(P, le1, le2, c1, c2, inc, cam, nx, ny, id)
  eta = (1 - cos(linspace(0, pi, ny+1)))/2;
  s0 = 0;  if ~isempty(P.strip), s0 = max(P.strip); end
  for j = 1:ny
    for i = 1:nx
      f0 = (i-1)/nx;  f1 = i/nx;
      a  = pt(eta(j),   f0 + 0.25/nx);
      bb = pt(eta(j+1), f0 + 0.25/nx);
      em = (eta(j)+eta(j+1))/2;
      cp = pt(em, f0 + 0.75/nx);
      chordv = pt(em, f1) - pt(em, f0);
      spanv  = pt(eta(j+1), f0) - pt(eta(j), f0);
      nv = cross(chordv, spanv);  nv = nv/norm(nv);
      P.a(end+1,:) = a;  P.b(end+1,:) = bb;  P.cp(end+1,:) = cp;  P.n(end+1,:) = nv;
      P.id(end+1,1) = id;  P.strip(end+1,1) = s0 + j;
      P.c(end+1,1) = c1 + em*(c2-c1);
      P.ds(end+1,1) = norm((le2(2:3)-le1(2:3))*(eta(j+1)-eta(j)));
    end
  end
  function p = pt(e, f)          % point on the cambered, twisted surface
    c = c1 + e*(c2-c1);
    le = le1 + e*(le2-le1);
    if id == 3
      p = le + [f*c, c*cam(f), 0];
    else
      p = le + [c*(f*cosd(inc) + cam(f)*sind(inc)), 0, c*(cam(f)*cosd(inc) - f*sind(inc))];
    end
  end
end

function V = horseshoe(p, a, b)   % velocity at points p per unit circulation
  far = [50 0 0];
  V = segment(p, a+far, a) + segment(p, a, b) + segment(p, b, b+far);
end

% Biot-Savart law for a straight vortex line from a to b
function V = segment(p, a, b)
  r1 = p - repmat(a, size(p,1), 1);  r2 = p - repmat(b, size(p,1), 1);
  cx = cross(r1, r2, 2);  d = sum(cx.^2, 2);
  n1 = sqrt(sum(r1.^2,2));  n2 = sqrt(sum(r2.^2,2));
  r0 = b - a;
  k = (r1*r0'./n1 - r2*r0'./n2) ./ (4*pi*d);
  k(d < 1e-12) = 0;              % point on the filament
  V = cx .* repmat(k, 1, 3);
end

% Builds the matrices used to solve for the vortex strengths
function A = influence(P)
  N = size(P.cp,1);  mid = (P.a + P.b)/2;
  A.n = zeros(N); A.u = zeros(N); A.v = zeros(N); A.w = zeros(N);
  for j = 1:N
    A.n(:,j) = sum(horseshoe(P.cp, P.a(j,:), P.b(j,:)) .* P.n, 2);
    V = horseshoe(mid, P.a(j,:), P.b(j,:));
    A.u(:,j) = V(:,1);  A.v(:,j) = V(:,2);  A.w(:,j) = V(:,3);
  end
end

% Finds the vortex strengths so that no air flows through any panel,
% then gets force F and moment M (Kutta-Joukowski theorem)
function [F, M, Fp] = solve(P, A, alpha, beta, V, rho)
  U = V*[cosd(alpha)*cosd(beta), -sind(beta), sind(alpha)*cosd(beta)];
  gam = A.n \ (-(P.n*U'));
  Vl = [A.u*gam + U(1), A.v*gam + U(2), A.w*gam + U(3)];
  Fp = rho*repmat(gam,1,3).*cross(Vl, P.b - P.a, 2);
  mid = (P.a + P.b)/2;
  F = sum(Fp, 1);
  M = sum(cross(mid, Fp, 2), 1);
end

% Adds up profile drag strip by strip, using the XFLR5 polars
function D = profileDrag(P, Fp, alpha, G, polW, polT)  % returns drag area (m^2)
  D = 0;  q = 0.5*G.rho*G.V^2;
  lift = Fp*[-sind(alpha); 0; cosd(alpha)];
  for s = unique(P.strip)'
    k = find(P.strip == s);  c = P.c(k(1));  dS = c*P.ds(k(1));  id = P.id(k(1));
    Cl = sum(lift(k))/(q*dS);
    if id == 1, pol = polW; else, pol = polT; end
    if id == 3, Cl = 0; end
    D = D + lookupCd(pol, G.V*c/G.nu, Cl)*dS;
  end
end

% Reads the Re, Cl and Cd values from XFLR5 polar .txt files
function pol = readPolars(folder)
  pol = struct('Re', {}, 'cl', {}, 'cd', {});
  f = dir(fullfile(folder, '*.txt'));
  for k = 1:numel(f)
    fid = fopen(fullfile(folder, f(k).name));
    Re = [];  data = zeros(0,2);
    while true
      t = fgetl(fid);  if ~ischar(t), break; end
      tok = regexp(t, 'Re\s*=\s*([\d\.]+)\s*e\s*(\d+)', 'tokens', 'once');
      if ~isempty(tok), Re = str2double(tok{1})*10^str2double(tok{2}); end
      v = sscanf(t, '%f');
      if numel(v) >= 3 && ~isempty(Re), data(end+1,:) = [v(2) v(3)]; end %#ok<AGROW>
    end
    fclose(fid);
    if ~isempty(Re) && size(data,1) > 3
      [~, i] = max(data(:,1));  [~, j] = min(data(1:i,1));   % attached branch
      d = data(j:i,:);  [cl, u] = unique(d(:,1));
      pol(end+1) = struct('Re', Re, 'cl', cl, 'cd', d(u,2)); %#ok<AGROW>
    end
  end
  if ~isempty(pol), [~, i] = sort([pol.Re]);  pol = pol(i); end
end

% Interpolates Cd for a given Reynolds number and Cl
function cd = lookupCd(pol, Re, Cl)
  R = [pol.Re];
  at = @(p) interp1(p.cl, p.cd, min(max(Cl, p.cl(1)), p.cl(end)));
  i = find(R <= Re, 1, 'last');
  if isempty(i), cd = at(pol(1));
  elseif i == numel(R), cd = at(pol(end));
  else
    w = (Re - R(i))/(R(i+1) - R(i));
    cd = (1-w)*at(pol(i)) + w*at(pol(i+1));
  end
end
