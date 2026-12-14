%% Problem 9 - Input-constrained MPC
scriptFolder = fileparts(mfilename('fullpath'));  % Problem 9
projectFolder = fileparts(scriptFolder);          % Repository root

modelFile = fullfile(projectFolder,'Problem 6','Models61.mat');

data = load(modelFile, ...
    'sysIdentified_d','AdSDE','BdSDE','CdSDE','Ts');
%% 1. Models and controller settings

[A4,B4,C4,D4] = ssdata(data.sysIdentified_d);
assert(all(D4(:) == 0), 'This prediction assumes D = 0.');

A5 = data.AdSDE;
B5 = data.BdSDE;
C5 = data.CdSDE;

Ts = data.Ts;
N = 60;                    % Prediction horizon in samples

Wz  = eye(2);               % Level tracking
Wu  = 0.01*eye(2);          % Deviation from preferred pump flows
Wdu = 0.10*eye(2);          % Flow changes between samples


% Save as <repository>/Problem 9/Run9.m. Run Problem 6/Run61.m first.
addpath(fullfile(projectFolder,'Problem 7'));
assert(exist('qpsolver','file')==2,'Missing Problem 7/qpsolver.m');
us = [300;300];                  % nominal physical flows, cm^3/s
Fprev = us;                      % last applied physical command
uPrevious = Fprev-us;            % deviation coordinates
Fmin = [0;0]; Fmax = [500;500];  % same assumptions as Problem 3
moveLimit = [10;10];             % experiment, cm^3/s per sample
R = repmat([2;0],N,1);           % level deviations, cm
Uref = zeros(2*N,1);
mpc4 = mpcDesign(A4,B4,C4,N,Wz,Wu,Wdu,Fmin-us,Fmax-us,moveLimit);
mpc5 = mpcDesign(A5,B5,C5,N,Wz,Wu,Wdu,Fmin-us,Fmax-us,moveLimit);

% One optimization per model. Compare with Problem 8 under identical settings.
controllers = {mpc4,mpc5};
t = (0:N-1)*Ts;
figure('Name','Problem 9 - Predicted levels, flows and moves');
tiledlayout(3,2);
for j = 1:2
    m = controllers{j};
    xhat = zeros(size(m.PhiX,2),1);
    [u,U,Z,info,g] = mpcCompute(m,xhat,uPrevious,R,Uref);
    U8 = -(m.H\g);
    Z8 = mpcPredict(m,xhat,U8);

    % Removing rate bounds must reproduce P8 when flow bounds are inactive.
    if all(U8>=m.lb & U8<=m.ub)
        [Ufree,test] = qpsolver(m.H,g,m.lb,m.ub,[],[],[],repmat(uPrevious,N,1));
        assert(test.exitflag>0 && norm(Ufree-U8,inf)<1e-4,'P8 comparison failed');
    end
    F = reshape(U,2,N)+us;
    F8 = reshape(U8,2,N)+us;
    dF = diff([Fprev F],1,2);
    dF8 = diff([Fprev F8],1,2);
    violation = max([0; F(:)-repmat(Fmax,N,1); repmat(Fmin,N,1)-F(:); ...
        abs(dF(:))-repmat(moveLimit,N,1)]);
    assert(violation<1e-6,'Constraint violation');
    fprintf('\nP%d, exitflag %d, max violation %.3g\n',j+3,info.exitflag,violation);
    fprintf('First physical command [%.4f, %.4f] cm^3/s\n',us+u);
    moves = table(t',F(1,:)',F(2,:)',dF(1,:)',dF(2,:)', ...
        'VariableNames',{'Time_s','F1','F2','dF1','dF2'});
    disp(moves(1:min(5,N),:))
    results(j) = struct('U',U,'Z',Z,'F',F,'dF',dF,'F8',F8,'Z8',Z8,'info',info);
    for i=1:2
        idx = i:2:2*N;
        nexttile(i); hold on
        plot(t+Ts,Z(idx),'LineWidth',1.5,'DisplayName',sprintf('P%d',j+3));
        if j==1
            yline(R(i),'k:','Reference','HandleVisibility','off');
            ylabel(sprintf('h_%d deviation [cm]',i));
        end
        grid on; legend('show','Location','best')
        nexttile(2+i); hold on
        stairs([t N*Ts],F(i,[1:end end]),'LineWidth',1.5,'DisplayName',sprintf('P%d',j+3));
        ylabel(sprintf('F_%d [cm^3/s]',i)); grid on
        nexttile(4+i); hold on
        stairs(t,dF(i,:),'LineWidth',1.5,'DisplayName',sprintf('P%d',j+3));
        if j==1
            yline(moveLimit(i),'k:'); yline(-moveLimit(i),'k:');
        end
        ylabel(sprintf('Change in F_%d [cm^3/s]',i)); xlabel('Time [s]'); grid on
    end
end

figure('Name','Problem 8 vs 9 - first 60 seconds');
tiledlayout(2,2);
for j=1:2
    for i=1:2
        nexttile
        stairs(t,results(j).F8(i,:),'--','LineWidth',1.5); hold on
        stairs(t,results(j).F(i,:),'LineWidth',1.5);
        title(sprintf('P%d model, pump %d',j+3,i));
        xlim([0 min(60,N*Ts)]); grid on
        xlabel('Time [s]'); ylabel('Flow [cm^3/s]');
        legend('Unconstrained','Constrained','Location','best');
    end
end

function mpc = mpcDesign(A,B,C,N,Wz,Wu,Wdu,umin,umax,limit)
% Build the prediction matrices and fixed terms of the regulator.

    nx = size(A,1);
    nu = size(B,2);
    nz = size(C,1);

    PhiX = zeros(N*nz,nx);
    Gamma = zeros(N*nz,N*nu);
    markov = zeros(nz,nu,N);
    Apower = eye(nx);

    for i = 1:N
        rows = (i-1)*nz + (1:nz);

        markov(:,:,i) = C*Apower*B;   % C*A^(i-1)*B
        Apower = Apower*A;
        PhiX(rows,:) = C*Apower;     % C*A^i
    end

    for i = 1:N
        rows = (i-1)*nz + (1:nz);

        for j = 1:i
            cols = (j-1)*nu + (1:nu);
            Gamma(rows,cols) = markov(:,:,i-j+1);
        end
    end

    % DeltaU = Lambda*U - I0*uPrevious.
    Lambda = kron(eye(N),eye(nu));
    if N > 1
        Lambda = Lambda - kron(diag(ones(N-1,1),-1),eye(nu));
    end
    I0 = [eye(nu); zeros((N-1)*nu,nu)];

    WzBar  = kron(eye(N),Wz);
    WuBar  = kron(eye(N),Wu);
    WduBar = kron(eye(N),Wdu);

    weightedGamma = WzBar*Gamma;
    weightedLambda = WduBar*Lambda;

    Hz  = weightedGamma.'*weightedGamma;
    Hu  = WuBar.'*WuBar;
    Hdu = weightedLambda.'*weightedLambda;

    mpc.H = Hz + Hu + Hdu;
    mpc.Mz = -weightedGamma.'*WzBar;
    mpc.Mu = -Hu;
    mpc.Mdu = -weightedLambda.'*WduBar*I0;

    mpc.PhiX = PhiX;
    mpc.Gamma = Gamma;
    mpc.nu = nu;
    mpc.N = N;
    mpc.Lambda = Lambda;
    mpc.I0 = I0;
    mpc.lb = repmat(umin(:),N,1);
    mpc.ub = repmat(umax(:),N,1);
    mpc.maxMove = repmat(limit(:),N,1);
end

function [u,U,Z,info,g] = mpcCompute(m,xhat,uPrevious,R,Uref)
    [~,b] = mpcPredict(m,xhat,[]);
    p = uPrevious(:);
    g = m.Mz*(R(:)-b) + m.Mu*Uref(:) + m.Mdu*p;
    % -limit <= Lambda*U - I0*p <= limit
    bl = m.I0*p - m.maxMove;
    bu = m.I0*p + m.maxMove;
    xinit = repmat(p,m.N,1);
    [U,info] = qpsolver(m.H,g,m.lb,m.ub,m.Lambda,bl,bu,xinit);
    assert(info.exitflag>0 && all(isfinite(U)) && ~isempty(U), ...
        'QP failed, exitflag %d',info.exitflag);
    u = U(1:m.nu);
    Z = mpcPredict(m,xhat,U);
end

function [Z,b] = mpcPredict(mpc,xhat,U)
% Predict the stacked output deviations over the horizon.

    b = mpc.PhiX*xhat(:);

    Z = b;
    if ~isempty(U)
        Z = b + mpc.Gamma*U(:);
    end
end
