Nc = 32; % Samples per bit (high enough that it's practically continuous time)
g1 = 1/sqrt(2); % Gain for antenna 1
g2 = -1/sqrt(2); % Gain for antenna 2
h = 0.7; % Modulation index
Ndata = 2000;% Number of data bits (must be even)
SNR = 9; % test 5:9
its = 30000; % Can lower this for lower snr values since errors rack up faster
delta_tau = 2; % Differential delay in samples (0 < delta_tau < Nc)

nextMilestone = 10; %This is to help me see the progress of the simulation, nothing more

% Frequency pulse (2RC, truncated as in demod10)
gNc = (1/(4*Nc)) * (1 - cos((2*pi*(0:2*Nc-1))/(2*Nc)))';
qNc = (0:2*Nc-1)/(4*Nc) - sin((0:2*Nc-1)*pi/Nc)/(4*pi);
qNc = qNc';
q_truncated = qNc(Nc/2+1:3*Nc/2); % Pulse truncation (demod10 line 9)

% generate sourceStates
sourceStates = deriveSourceStates();
phaseValues = 0:0.2:1.8;   % 10 possible phase values (because of Rimoldi's tilted phase)
bitValues = [-1, 1];       % 2 possible bit values

% This is a lookup table: [theta_km1_D1, theta_km1_D2, D1, D2]
stateLabel = zeros(400, 4);

% Populate stateLabel LUT
for dest = 1:400
    [thetaD2_idx, thetaD1_idx, D2_idx, D1_idx] = ind2sub([10,10,2,2], dest);
    theta_km1_D1 = phaseValues(thetaD1_idx) * pi;
    theta_km1_D2 = phaseValues(thetaD2_idx) * pi;
    D1 = bitValues(D1_idx);
    D2 = bitValues(D2_idx);
    stateLabel(dest, :) = [theta_km1_D1, theta_km1_D2, D1, D2];
end

% Load bestBits for transmitter trellis termination
% this matrix contains the bits that, for any given state, reach state 40
% the fastest. These bits were calculated using shortestPathToState40.m
load bitsToState40.mat; 

% The loop then adds a 1 followed by 0 however many times necessary to stay in
% state 40. Reference the 40-state trellis if you are still confused (run
% trellisDiagrams.m)
for i = 1:length(bestBits)
    vec = bestBits{i};
    len = length(vec);
    while len < 10
        vec = [vec, 1, 0];
        len = length(vec);
    end
    bestBits{i} = vec;
end


% BER simulation loop
BER = zeros(size(SNR));
for idx1 = 1:length(SNR)
    snr = 10^(0.1 * SNR(idx1));
    nvar = Nc / (2 * snr);
    nstd = sqrt(nvar);
    bitErrorCount = 0;

    for idx2 = 1:its
        % Generate random bits
        b = randi([0 1], 1, Ndata);

        %Split into two halves
        b1 = b(1:Ndata/2);
        b2 = b(Ndata/2+1:end);

        %Form D1 and D2 (symbols instead of bits)
        D1 = 2 * b1 - 1;
        D2 = 2 * b2 - 1;

        % Compute states and termination sequences
        state1 = getCurrentState(D1);
        state2 = getCurrentState(D2);
        E1 = 2 * bestBits{state1} - 1;
        E2 = 2 * bestBits{state2} - 1;

        % Fixed B sequences (from paper)
        B2 = [-1 -1 -1 -1 -1 -1 -1 -1 -1 1]; % To state (π, +1)
        B3 = [1 1 -1 1 -1 1 -1 1 -1 1];

        % Unterminated sequences
        a1_UT = [D1, E1, B2, -D2, -E2];
        a2_UT = [D2, E2, B3, -D1, -E1];

        % Terminate
        state1 = getCurrentState(a1_UT);
        state2 = getCurrentState(a2_UT);
        T1 = 2 * bestBits{state1} - 1;
        T2 = 2 * bestBits{state2} - 1;

        a1 = [-1 D1, E1, B2, -D2, -E2, T1]; % Prepend -1 as in original
        a2 = [-1 D2, E2, B3, -D1, -E1, T2];

        % Generate CPM signals
        sc1 = makeCPM(a1, gNc, Nc, h);
        sc2 = makeCPM(a2, gNc, Nc, h);

        % Apply delay to sc2 (positive delta_tau)
        % sc2_delayed = [zeros(delta_tau, 1); sc2(1:end-delta_tau)];
        sc2_delayed = [zeros(delta_tau, 1); sc2];
        sc1_new = [sc1; zeros(delta_tau, 1)];


        % Noise
        zc = nstd * (randn(size(sc1_new)) + 1i * randn(size(sc1_new)));

        % Received signal
        rc = g1*sc1_new + g2*sc2_delayed + zc;

        % Pre-calculate all the necessary integrals to save on computation.
        % We can simply index to the ones we need in the Viterbi Algorithm
        I = calcIntegrals(rc, Ndata/2, Nc, q_truncated, delta_tau, h);

        % Demodulation with 400-state Viterbi Algorithm
        bits = VA(I, sourceStates, g1, g2, stateLabel);

        % Count errors
        errors = sum(bits~=b);

        bitErrorCount = bitErrorCount + errors;

        % Just to see how many errors we've gotten. There are better ways
        % to do this but it works
        if bitErrorCount >= nextMilestone
            fprintf("%d errors\n",nextMilestone);
            nextMilestone = nextMilestone + 5;
        end

    end
    BER(idx1) = bitErrorCount / (Ndata * its);
    fprintf("Progress: %.2f%%\n", idx1 / length(SNR) * 100);
end

% Plot BER
figure(1);
semilogy(SNR, BER, 'b-o');
xlabel('Eb/N0 (dB)'); ylabel('BER'); grid on;


function I = calcIntegrals(rc, Ndata_2, Nc, q_truncated, delta_tau, h)
    %This is setting up the matrix of 28 possible Integrals needed in the VA
    
    %Ensure rc is a column vector
    if size(rc,2) > 1
        rc = rc.';
    end
    
    %Ensure q_truncated is a column vector
    if size(q_truncated,2) > 1
        q_truncated = q_truncated.';
    end
    
    q2 = [zeros(delta_tau,1); q_truncated(1:Nc-delta_tau)];
    q1 = [q_truncated(Nc-delta_tau+1:Nc); 0.5*ones(Nc-delta_tau,1)];
    
    mya = [-1, -1];
    phi = 2*pi*h * (mya(1) * q1 + mya(2) * q2);
    ephi00 = exp(1i*phi);
    
    mya = [-1, 1];
    phi = 2*pi*h * (mya(1) * q1 + mya(2) * q2);
    ephi01 = exp(1i*phi);
    
    mya = [1, -1];
    phi = 2*pi*h * (mya(1) * q1 + mya(2) * q2);
    ephi10 = exp(1i*phi);
    
    mya = [1, 1];
    phi = 2*pi*h * (mya(1) * q1 + mya(2) * q2);
    ephi11 = exp(1i*phi);
    
    phi_simple0 = -2*pi*h*q_truncated;
    phi_simple1 = 2*pi*h*q_truncated;
    
    ephi0 = exp(1i*phi_simple0);
    ephi1 = exp(1i*phi_simple1);
    
    % Calculate the 8 possibilities for the last two terms in Eq. (33)
    thing1 = zeros(8,1);
    thing2 = zeros(8,1);
    
    % D1(k) = -1, D2(k-1) = -1, D2(k) = -1
    thing1(1) = ephi00'*ephi0;
    
    % D1(k) = -1, D2(k-1) = -1, D2(k) = +1
    thing1(2) = ephi01'*ephi0;
    
    % D1(k) = -1, D2(k-1) = +1, D2(k) = -1
    thing1(3) = ephi10'*ephi0;
    
    % D1(k) = -1, D2(k-1) = +1, D2(k) = +1
    thing1(4) = ephi11'*ephi0;
    
    % D1(k) = +1, D2(k-1) = -1, D2(k) = -1
    thing1(5) = ephi00'*ephi1;
    
    % D1(k) = +1, D2(k-1) = -1, D2(k) = +1
    thing1(6) = ephi01'*ephi1;
    
    % D1(k) = +1, D2(k-1) = +1, D2(k) = -1
    thing1(7) = ephi10'*ephi1;
    
    % D1(k) = +1, D2(k-1) = +1, D2(k) = +1
    thing1(8) = ephi11'*ephi1;
    
    
    
    % D2(k) = -1, D1(k-1) = -1, D1(k) = -1
    thing2(1) = ephi0'*ephi00;
    
    % D2(k) = -1, D1(k-1) = -1, D1(k) = +1
    thing2(2) = ephi0'*ephi01;
    
    % D2(k) = -1, D1(k-1) = +1, D1(k) = -1
    thing2(3) = ephi0'*ephi10;
    
    % D2(k) = -1, D1(k-1) = +1, D1(k) = +1
    thing2(4) = ephi0'*ephi11;
    
    % D2(k) = +1, D1(k-1) = -1, D1(k) = -1
    thing2(5) = ephi1'*ephi00;
    
    % D2(k) = +1, D1(k-1) = -1, D1(k) = +1
    thing2(6) = ephi1'*ephi01;
    
    % D2(k) = +1, D1(k-1) = +1, D1(k) = -1
    thing2(7) = ephi1'*ephi10;
    
    % D2(k) = +1, D1(k-1) = +1, D1(k) = +1
    thing2(8) = ephi1'*ephi11;
    
    I = zeros(28,Ndata_2);
    for k = 0:Ndata_2-1+10
        start_idx1 = 3*Nc/2 + k*Nc; % Truncated integration start
        start_idx2 = start_idx1 + (Ndata_2+10+10)*Nc;
        myr1 = rc((start_idx1+1):(start_idx1 + Nc)); % Current symbol interval
        myr2 = rc((start_idx2+1):(start_idx2+Nc));
    
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % 1st Term, D1-only: 2 possible
        I(1, k+1) = ephi0' * myr1;
        I(2, k+1) = ephi1' * myr1;
    
        % 2nd Term, D2-only: 2 possible
        I(3, k+1) = ephi0.' * myr2;
        I(4, k+1) = ephi1.' * myr2;
    
        % 3rd Term: 4 possible
        I(5, k+1) = ephi00' * myr1;
        I(6, k+1) = ephi01' * myr1;
        I(7, k+1) = ephi10' * myr1;
        I(8, k+1) = ephi11' * myr1;
    
        % 4th Term: 4 possible
        I(9,  k+1) = ephi00.' * myr2;
        I(10, k+1) = ephi01.' * myr2;
        I(11, k+1) = ephi10.' * myr2;
        I(12, k+1) = ephi11.' * myr2;
    
        % 5th and 6th terms (calculated earlier)
        I(13:20, k+1) = thing1;
        I(21:28, k+1) = thing2;
    
    end

end

function bits = VA(I, sourceStates, g1, g2, stateLabel)
    h = 0.7; % Modulation Index
    ND = size(I,2);
    
    numStates = 400;
    pathMetric = -inf * ones(numStates, ND);
    survivorState = zeros(numStates, ND);
    
    % Iterate over symbols k = 0 to ND-1 (for D1/D2 blocks)
    v = 0; % Tilted phase initialization

    for k = 0:ND-1

        v = v + pi*h;

        if k == 0
    
            D1_km1 = -1;
            D2_km1 = -1;
            d1_km1 = 0.5* (D1_km1 + 1);
            d2_km1 = 0.5* (D2_km1 + 1);
            theta_km1_D1 = 0;
            theta_km1_D2 = 0;
            theta_km2_D1 = theta_km1_D1 - pi*h*(D1_km1+1); % This is Zero
            theta_km2_D2 = theta_km1_D2 - pi*h*(D2_km1+1); % This is Zero
    
    
            % 4 starting branch metrics to calculate manually before the
            % main loop
            D1 = -1; D2 = -1;
            d1 = 0.5* (D1 + 1);
            d2 = 0.5* (D2 + 1);
            index1 = 1 + d1;
            index2 = 3 + d2;
            index3 = 5 + 2*d2_km1 + d2;
            index4 = 9 + 2*d1_km1 + d1;
            index5 = 13 + 4*d1 + 2*d2_km1 + d2;
            index6 = 21 + 4*d2 + 2*d1_km1 + d1;
    
            pathMetric(1,k+1) = real(...
                conj(g1) * exp(-1i * (theta_km1_D1-v))        * I(index1,k+1) ...
                - conj(g1) * exp(1i * (theta_km1_D2-v))       * I(index2,k+1) ...
                + conj(g2) * exp(-1i*(theta_km2_D2-(v-pi*h))) * I(index3,k+1) ...
                + conj(g2) * exp(1i*(theta_km2_D1-(v-pi*h)))  * I(index4,k+1) ...
                - g1 * conj(g2) * exp(1i*(theta_km1_D1-v)) * exp(-1i*(theta_km2_D2-(v-pi*h))) * I(index5, k+1) ...
                + g1 * conj(g2) * exp(-1i*(theta_km1_D2-v)) * exp( 1i*(theta_km2_D1-(v-pi*h))) * I(index6, k+1));
            survivorState(1,k+1) = 1;
    
            D1 = -1; D2 = 1;
            d1 = 0.5* (D1 + 1);
            d2 = 0.5* (D2 + 1);
            index1 = 1 + d1;
            index2 = 3 + d2;
            index3 = 5 + 2*d2_km1 + d2;
            index4 = 9 + 2*d1_km1 + d1;
            index5 = 13 + 4*d1 + 2*d2_km1 + d2;
            index6 = 21 + 4*d2 + 2*d1_km1 + d1;
    
            pathMetric(108,k+1) = real(...
                conj(g1) * exp(-1i * (theta_km1_D1-v))        * I(index1,k+1) ...
                - conj(g1) * exp(1i * (theta_km1_D2-v))       * I(index2,k+1) ...
                + conj(g2) * exp(-1i*(theta_km2_D2-(v-pi*h))) * I(index3,k+1) ...
                + conj(g2) * exp(1i*(theta_km2_D1-(v-pi*h)))  * I(index4,k+1) ...
                - g1 * conj(g2) * exp(1i*(theta_km1_D1-v)) * exp(-1i*(theta_km2_D2-(v-pi*h))) * I(index5, k+1) ...
                + g1 * conj(g2) * exp(-1i*(theta_km1_D2-v)) * exp( 1i*(theta_km2_D1-(v-pi*h))) * I(index6, k+1));
            survivorState(108,k+1) = 1;
    
            D1 = 1; D2 = -1;
            d1 = 0.5* (D1 + 1);
            d2 = 0.5* (D2 + 1);
            index1 = 1 + d1;
            index2 = 3 + d2;
            index3 = 5 + 2*d2_km1 + d2;
            index4 = 9 + 2*d1_km1 + d1;
            index5 = 13 + 4*d1 + 2*d2_km1 + d2;
            index6 = 21 + 4*d2 + 2*d1_km1 + d1;
    
            pathMetric(271,k+1) = real(...
                conj(g1) * exp(-1i * (theta_km1_D1-v))        * I(index1,k+1) ...
                - conj(g1) * exp(1i * (theta_km1_D2-v))       * I(index2,k+1) ...
                + conj(g2) * exp(-1i*(theta_km2_D2-(v-pi*h))) * I(index3,k+1) ...
                + conj(g2) * exp(1i*(theta_km2_D1-(v-pi*h)))  * I(index4,k+1) ...
                - g1 * conj(g2) * exp(1i*(theta_km1_D1-v)) * exp(-1i*(theta_km2_D2-(v-pi*h))) * I(index5, k+1) ...
                + g1 * conj(g2) * exp(-1i*(theta_km1_D2-v)) * exp( 1i*(theta_km2_D1-(v-pi*h))) * I(index6, k+1));
            survivorState(271,k+1) = 1;
    
            D1 = 1; D2 = 1;
            d1 = 0.5* (D1 + 1);
            d2 = 0.5* (D2 + 1);
            index1 = 1 + d1;
            index2 = 3 + d2;
            index3 = 5 + 2*d2_km1 + d2;
            index4 = 9 + 2*d1_km1 + d1;
            index5 = 13 + 4*d1 + 2*d2_km1 + d2;
            index6 = 21 + 4*d2 + 2*d1_km1 + d1;
    
            pathMetric(378,k+1) = real(...
                conj(g1) * exp(-1i * (theta_km1_D1-v))        * I(index1,k+1) ...
                - conj(g1) * exp(1i * (theta_km1_D2-v))       * I(index2,k+1) ...
                + conj(g2) * exp(-1i*(theta_km2_D2-(v-pi*h))) * I(index3,k+1) ...
                + conj(g2) * exp(1i*(theta_km2_D1-(v-pi*h)))  * I(index4,k+1) ...
                - g1 * conj(g2) * exp(1i*(theta_km1_D1-v)) * exp(-1i*(theta_km2_D2-(v-pi*h))) * I(index5, k+1) ...
                + g1 * conj(g2) * exp(-1i*(theta_km1_D2-v)) * exp( 1i*(theta_km2_D1-(v-pi*h))) * I(index6, k+1));
            survivorState(378,k+1) = 1;
            %fprintf(1,'378!\n');
        else
            % For each state, compute the 4 corresponding branch metrics 
            
            for dest = 1:numStates
                D1 = stateLabel(dest, 3);
                D2 = stateLabel(dest, 4);
    
                d1 = 0.5* (D1 + 1);
                d2 = 0.5* (D2 + 1);
                index1 = 1 + d1;
                index2 = 3 + d2;
    
                % 4 possible branches
                branchMetrics = zeros(4, 1);
    
                for br = 1:4
                    src = sourceStates(dest, br);
    
                    theta_km1_D1 = stateLabel(src, 1);
                    theta_km1_D2 = stateLabel(src, 2);
    
                    D1_km1 = stateLabel(src, 3); %This is D1(k-1)
                    D2_km1 = stateLabel(src, 4); %This is D2(k-1)
                    d1_km1 = 0.5*(D1_km1 + 1);
                    d2_km1 = 0.5*(D2_km1 + 1);
    
                    index3 = 5 + 2*d2_km1 + d2;
                    index4 = 9 + 2*d1_km1 + d1;
                    index5 = 13 + 4*d1 + 2*d2_km1 + d2;
                    index6 = 21 + 4*d2 + 2*d1_km1 + d1;
    
                    theta_km2_D1 = theta_km1_D1 - pi*h*(D1_km1+1);
                    theta_km2_D2 = theta_km1_D2 - pi*h*(D2_km1+1);
    
                    % Phase updates per eq. (37), with tilted phase v
    
                    branchMetrics(br) = ...
                        conj(g1) * exp(-1i * (theta_km1_D1-v))        * I(index1,k+1) ...
                        - conj(g1) * exp(1i * (theta_km1_D2-v))       * I(index2,k+1) ...
                        + conj(g2) * exp(-1i*(theta_km2_D2-(v-pi*h))) * I(index3,k+1) ...
                        + conj(g2) * exp(1i*(theta_km2_D1-(v-pi*h)))  * I(index4,k+1) ...
                        - g1 * conj(g2) * exp(1i*(theta_km1_D1-v)) * exp(-1i*(theta_km2_D2-(v-pi*h))) * I(index5, k+1) ...
                        + g1 * conj(g2) * exp(-1i*(theta_km1_D2-v)) * exp( 1i*(theta_km2_D1-(v-pi*h))) * I(index6, k+1);
    
                    branchMetrics(br) = real(branchMetrics(br));
    
                end
    
                % For each dest, select max over 4 sources using sourceStates
                for src_br = 1:4
                    src = sourceStates(dest, src_br);
                    if pathMetric(src, k) + branchMetrics(src_br) > pathMetric(dest, k+1)
                        pathMetric(dest, k+1) = pathMetric(src, k) + branchMetrics(src_br);
                        survivorState(dest, k+1) = src;
                    end
                end
            end
        end
    end
    
    % Traceback 
    sequence = zeros(ND+1, 1);
    [~, maxIdx] = max(pathMetric(:, end));
    sequence(end) = maxIdx;
    for ip = ND :-1:1
        sequence(ip) = survivorState(sequence(ip+1), ip);
    end
    
    % Extract bits from state transitions
    
    bitsD1 = zeros(1, ND-10);
    bitsD2 = zeros(1, ND-10);
    bIdx = 1;
    for i = 2:(length(sequence)-10)
        prevState = sequence(i);
        currState = sequence(i+1);
    
        % decodeState2bitsFcn returns two bits [d1, d2] for the transition.
        [d1, d2] = decodeState2bits(prevState, currState, sourceStates);
        bitsD1(bIdx) = d1;
        bitsD2(bIdx) = d2;
        bIdx = bIdx + 1;
    end
    
    % Return combined bits corresponding to the full D1 and D2
    bits = [bitsD1, bitsD2];
    
end

function [b1, b2] = decodeState2bits(prev_state, curr_state, sourceStates)
    possibilities = [-1 -1; -1 1; 1 -1; 1 1];
    
    % Which of the 4 incoming branches matched prev_state  ?
    col = find(sourceStates(curr_state, :) == prev_state, 1, 'first');
    if isempty(col)
        error('No valid transition found!');
    end
    bits = (possibilities(col, :) + 1) / 2;
    
    b1 = bits(1);
    b2 = bits(2);

end

function state = getCurrentState(a)
    % State is detemined by phase and last bit
    phase = -0.7;
    for i = 2:length(a)
        % Decrement phase by 0.7 for the first step
        if a(i-1) == -1
            phase = phase - 0.7;
        else
            phase = phase + 0.7;
        end
    end
    phase = mod(round(phase,1),2);
    StateBit = (a(end)+1)/2;
    state = 40 - round(20*phase + StateBit);
end

function s = makeCPM(a,g,N,h)
    temp = zeros(N*(length(a)-1)+1,1);
    temp(1:N:end) = a;
    dphi = 2*pi*h*conv(temp,g);
    phi = filter([0 1],[1 -1],dphi);
    % figure(222); plot(phi); grid on; xticks(0:32:length(phi)-1);
    s = exp(1i*phi);
end