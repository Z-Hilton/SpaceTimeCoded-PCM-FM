% MATLAB Code to Draw Trellis Diagrams - Zach Hilton
clc; clear; close all;

num_phase_states = 20; % Number of phase states
num_states = 40;       % Total states (20 phase states * 2 correlative states)
mod_index = 0.7;      % Modulation index
num_time_steps = 3;    % Number of time steps

% Define state labels
phases = (0:num_phase_states-1) * pi * 0.1;
states = cell(num_states, 1);

for i = 1:num_phase_states
    states{2*i-1} = sprintf('{%.1f\\pi, -1}', phases(i)/pi);
    states{2*i} = sprintf('{%.1f\\pi, +1}', phases(i)/pi);
end

for t = 1:num_time_steps
    for s = 1:num_states
        text(t+0.03, s, num2str(40-s+1), 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
    end
end
%% Full 40 state PCMFM trellis
figure(1);
set(gcf, 'Position', [500, 0, 1000, 1000]); 
hold on;
title('40-State Trellis Diagram (PCM/FM)');
% xlabel('Time Steps');
xticklabels([]);
ylabel('States');
set(gca, 'YTick', 1:num_states, 'YTickLabel', states);

% Plot states for each time step
for t = 1:num_time_steps
    for s = 1:num_states
        plot(t, s, 'ko', 'MarkerFaceColor', 'k'); % Black circles for states
    end
end


% Define transitions for "even phase states" in the 1st, 3rd, etc time steps
for t = 1:2:num_time_steps-1
    for phase_idx = 0:2:num_phase_states-1 % Only even phase indices (0, 2, 4, ...)
        % Get current state indices for {phase_idx*pi/10, +1} and {phase_idx*pi/10, -1}
        current_state_plus = phase_idx*2 + 2; % Index for {phase_idx*pi/10, +1}
        current_state_minus = phase_idx*2 + 1; % Index for {phase_idx*pi/10, -1}
        
        % Compute next phases based on modulation index (h = 7/10)
        next_phase_plus = mod(phase_idx + mod_index*num_phase_states/2, num_phase_states);
        next_phase_minus = mod(phase_idx - mod_index*num_phase_states/2, num_phase_states);
        
        % Map to next state indices (one solid line to {new phase, +1}, one dotted line to {new phase, -1})
        next_state_plus_plus = next_phase_plus*2 + 2; % {new phase, +1}
        next_state_plus_minus = next_phase_plus*2 + 1; % {new phase, -1}
        next_state_minus_plus = next_phase_minus*2 + 2; % {new phase, +1}
        next_state_minus_minus = next_phase_minus*2 + 1; % {new phase, -1}
        
        % Plot transitions for current_state_plus ({phase_idx*pi/10, +1})
        plot([t t+1], [current_state_plus next_state_plus_plus], 'b'); % Solid line to {new phase, +1}
        plot([t t+1], [current_state_plus next_state_plus_minus], 'r--'); % Dotted line to {new phase, -1}
        
        % Plot transitions for current_state_minus ({phase_idx*pi/10, -1})
        plot([t t+1], [current_state_minus next_state_minus_plus], 'b'); % Solid line to {new phase, +1}
        plot([t t+1], [current_state_minus next_state_minus_minus], 'r--'); % Dotted line to {new phase, -1}
    end
end

% Define transitions for "odd phase states" in the 2nd, 4th, etc time steps
for t = 2:2:num_time_steps-1
    for phase_idx = 1:2:num_phase_states-1 % Only even phase indices (0, 2, 4, ...)
        % Get current state indices for {phase_idx*pi/10, +1} and {phase_idx*pi/10, -1}
        current_state_plus = phase_idx*2 + 2; % Index for {phase_idx*pi/10, +1}
        current_state_minus = phase_idx*2 + 1; % Index for {phase_idx*pi/10, -1}
        
        % Compute next phases based on modulation index (h = 7/10)
        next_phase_plus = mod(phase_idx + mod_index*num_phase_states/2, num_phase_states);
        next_phase_minus = mod(phase_idx - mod_index*num_phase_states/2, num_phase_states);
        
        % Map to next state indices (one solid line to {new phase, +1}, one dotted line to {new phase, -1})
        next_state_plus_plus = next_phase_plus*2 + 2; % {new phase, +1}
        next_state_plus_minus = next_phase_plus*2 + 1; % {new phase, -1}
        next_state_minus_plus = next_phase_minus*2 + 2; % {new phase, +1}
        next_state_minus_minus = next_phase_minus*2 + 1; % {new phase, -1}
        
        % Plot transitions for current_state_plus ({phase_idx*pi/10, +1})
        plot([t t+1], [current_state_plus next_state_plus_plus], 'b'); % Solid line to {new phase, +1}
        plot([t t+1], [current_state_plus next_state_plus_minus], 'r--'); % Dotted line to {new phase, -1}
        
        % Plot transitions for current_state_minus ({phase_idx*pi/10, -1})
        plot([t t+1], [current_state_minus next_state_minus_plus], 'b'); % Solid line to {new phase, +1}
        plot([t t+1], [current_state_minus next_state_minus_minus], 'r--'); % Dotted line to {new phase, -1}
    end
end

% Adjust plot limits and grid
xlim([1 num_time_steps]);
ylim([0 num_states]);
grid on;



%% Reduced 20-state (tilted-phase) PCM/FM trellis
% Define state labels
num_tilted_phase_states = num_phase_states/2;
phases = (0:2:num_phase_states-1) * pi / 10;
states = cell(num_tilted_phase_states, 1);
for i = 1:num_tilted_phase_states
    states{2*i-1} = sprintf('{%.1f\\pi, -1}', phases(i)/pi);
    states{2*i} = sprintf('{%.1f\\pi, +1}', phases(i)/pi);
end

figure(2)
set(gcf, 'Position', [0, 0, 500, 1000]); 
hold on;
title('Reduced 20-state (tilted-phase) PCM/FM trellis');
% xlabel('Time Steps');
xticklabels([]);
ylabel('States');
set(gca, 'YTick', 1:num_states/2, 'YTickLabel', states);

% Plot states for each time step
for t = 1:num_time_steps
    for s = 1:num_states/2
        plot(t, s, 'ko', 'MarkerFaceColor', 'k'); % Black circles for states
    end
end

t = 1;
for k = 1:2:19
plot([t t+1], [k k+1], 'b'); % Solid line to {new phase, +1}
plot([t t+1], [k k], 'r--'); % Dotted line to {new phase, -1}
end

for k = 2:2:20
    if k==6 
        plot([t t+1], [k k+14], 'b');
        plot([t t+1], [k mod(k+13,20)], 'r--');
    
    else
        plot([t t+1], [k mod(k+14,20)], 'b');
        plot([t t+1], [k mod(k+13,20)], 'r--');
    end
end


xlim([1 num_time_steps/2+0.5]);
ylim([0 num_states/2]);
grid on;
hold off;


%% 10-State (tilted-phase with pulse truncation) PCM/FM trellis
% Define state labels
phases = (0:2:num_phase_states-1) * pi / 10;
states = cell(num_tilted_phase_states, 1);
for i = 1:num_tilted_phase_states
    states{i} = sprintf('{%.1f\\pi}', phases(i)/pi);
end


figure; % Create a new figure
set(gcf, 'Position', [0, 0, 500, 500]); 
hold on;
title('10-State (tilted-phase with pulse truncation) PCM/FM trellis');
% xlabel('Time Steps');
xticklabels([]);
ylabel('States');
set(gca, 'YTick', 1:num_states/2, 'YTickLabel', states);

% Plot states for each time step
for t = 1:num_time_steps
    for s = 1:num_states/4
        plot(t, s, 'ko', 'MarkerFaceColor', 'k'); % Black circles for states
    end
end

for t = 1:2
    for k = 1:10
        plot([t t+1], [k k], 'r--'); % Dotted line to {new phase, -1}
    end
    
    for k = 1:10
        if k==3
            plot([t t+1], [k k+7], 'b');
        
        else
            plot([t t+1], [k mod(k+7,10)], 'b');
        end
    end
 end


xlim([1 num_time_steps/2+0.5]);
ylim([0.8 num_states/4]);
grid on;
hold off;

%% 10-State Evolution (tilted-phase with pulse truncation) PCM/FM trellis
% Define state labels

phases = (0:2:num_phase_states-1) * pi / 10;
states = cell(num_tilted_phase_states, 1);
for i = 1:num_tilted_phase_states
    states{i} = sprintf('{%.1f\\pi}', phases(i)/pi);
end

num_time_steps = 10+1;

figure; % Create a new figure
set(gcf, 'Position', [0, 0, 1000, 500]); 
hold on;
title('10-State Evolution (tilted-phase with pulse truncation) PCM/FM trellis');
% xlabel('Time Steps');
xticklabels([]);
ylabel('States');
set(gca, 'YTick', 1:num_states/2, 'YTickLabel', states);

% Plot states for each time step
for t = 1:num_time_steps
    for s = 1:num_states/4
        plot(t, s, 'ko', 'MarkerFaceColor', 'k'); % Black circles for states
    end
end
trellis_expansion =[1 0 0 0 0 0 0 0 0 0; ...
                    1 8 0 0 0 0 0 0 0 0; ...
                    1 8 5 0 0 0 0 0 0 0; ...
                    1 8 5 2 0 0 0 0 0 0; ...
                    1 8 5 2 9 0 0 0 0 0; ...
                    1 8 5 2 9 6 0 0 0 0; ...
                    1 8 5 2 9 6 3 0 0 0; ...
                    1 8 5 2 9 6 3 10 0 0;...
                    1 8 5 2 9 6 3 10 7 0;...
                    1 8 5 2 9 6 3 10 7 4];

for t = 1:num_time_steps-1
    for k = trellis_expansion(t,:)
        if k ~= 0;
            plot([t t+1], [k k], 'r--'); % Dotted line to {new phase, -1}
        end
    end
    
    for k = trellis_expansion(t,:)
        if k ~= 0;
            if k==3
                plot([t t+1], [k k+7], 'b');
            else
                plot([t t+1], [k mod(k+7,10)], 'b');
            end
        end
    end
 end


xlim([1 num_time_steps]);
ylim([0.8 num_states/4]);
grid on;
hold off;