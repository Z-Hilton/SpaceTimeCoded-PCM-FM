bestBits = cell(40,1);
termlengths = zeros(40,1);

piPaths = cell(40, 1);
piLengths = zeros(40, 1);

for i=1:40
    bestBits{i} = fastestPathToState40(i);
    termlengths(i)  = length(fastestPathToState40(i));
    piPaths{i} = fastestPathToOffset20(i);
    piLengths(i) = length(piPaths{i});
end

function bit_sequence = fastestPathToState40(start_state)
    
    % Define state transitions from the trellis diagram
    [zero_trans, one_trans] = defineTransitions();
    
    % Initialize distance tracking
    distances = Inf(40, 1);
    distances(start_state) = 0;
    
    % Initialize path tracking
    previous = zeros(40, 1);
    bit_used = zeros(40, 1);
    
    % Initialize queue for BFS
    queue = start_state;
    visited = false(40, 1);
    visited(start_state) = true;
    
    % BFS to find shortest path
    while ~isempty(queue)
        current = queue(1);
        queue(1) = [];
        
        % If we've reached the target state, we're done
        if current == 40
            break;
        end
        
        % Try transition with input 0
        next_with_0 = zero_trans(current);
        if ~visited(next_with_0)
            distances(next_with_0) = distances(current) + 1;
            previous(next_with_0) = current;
            bit_used(next_with_0) = 0;
            visited(next_with_0) = true;
            queue(end+1) = next_with_0;
        end
        
        % Try transition with input 1
        next_with_1 = one_trans(current);
        if ~visited(next_with_1)
            distances(next_with_1) = distances(current) + 1;
            previous(next_with_1) = current;
            bit_used(next_with_1) = 1;
            visited(next_with_1) = true;
            queue(end+1) = next_with_1;
        end
    end
    
    % Reconstruct bit sequence
    bit_sequence = [];
    if distances(40) ~= Inf
        current = 40;
        while current ~= start_state
            prev = previous(current);
            bit_sequence = [bit_used(current), bit_sequence];
            current = prev;
        end
    end
end

function bit_sequence = fastestPathToOffset20(start_state)
    % Calculate the fastest path to reach a state that is exactly 20 away from the starting state
    % If start_state <= 20, target is start_state+20, otherwise target is start_state-20
    if start_state <= 20
        target_state = start_state + 20;
    else
        target_state = start_state - 20;
    end
    
    % Define state transitions from the trellis diagram
    [zero_trans, one_trans] = defineTransitions();
    
    % Initialize distance tracking
    distances = Inf(40, 1);
    distances(start_state) = 0;
    
    % Initialize path tracking
    previous = zeros(40, 1);
    bit_used = zeros(40, 1);
    
    % Initialize queue for BFS
    queue = start_state;
    visited = false(40, 1);
    visited(start_state) = true;
    
    % BFS to find shortest path
    while ~isempty(queue)
        current = queue(1);
        queue(1) = [];
        
        % If we've reached the target state, we're done
        if current == target_state
            break;
        end
        
        % Try transition with input 0
        next_with_0 = zero_trans(current);
        if ~visited(next_with_0)
            distances(next_with_0) = distances(current) + 1;
            previous(next_with_0) = current;
            bit_used(next_with_0) = 0;
            visited(next_with_0) = true;
            queue(end+1) = next_with_0;
        end
        
        % Try transition with input 1
        next_with_1 = one_trans(current);
        if ~visited(next_with_1)
            distances(next_with_1) = distances(current) + 1;
            previous(next_with_1) = current;
            bit_used(next_with_1) = 1;
            visited(next_with_1) = true;
            queue(end+1) = next_with_1;
        end
    end
    
    % Reconstruct bit sequence
    bit_sequence = [];
    if distances(target_state) ~= Inf
        current = target_state;
        while current ~= start_state
            prev = previous(current);
            bit_sequence = [bit_used(current), bit_sequence];
            current = prev;
        end
    end
end

function [zero_transitions, one_transitions] = defineTransitions()
    % Init transition arrays
    zero_transitions = zeros(40, 1); % Where each state goes with input 0
    one_transitions = zeros(40, 1);  % Where each state goes with input 1
    
    one_transitions(1) = 27; zero_transitions(1) = 28;
    one_transitions(2) = 15; zero_transitions(2) = 16;
    one_transitions(3) = 29; zero_transitions(3) = 30;
    one_transitions(4) = 17; zero_transitions(4) = 18;
    one_transitions(5) = 31; zero_transitions(5) = 32;
    one_transitions(6) = 19; zero_transitions(6) = 20;
    one_transitions(7) = 33; zero_transitions(7) = 34;
    one_transitions(8) = 21; zero_transitions(8) = 22;
    one_transitions(9) = 35; zero_transitions(9) = 36;
    one_transitions(10) = 23; zero_transitions(10) = 24;
    one_transitions(11) = 37; zero_transitions(11) = 38;
    one_transitions(12) = 25; zero_transitions(12) = 26;
    one_transitions(13) = 39; zero_transitions(13) = 40;
    one_transitions(14) = 27; zero_transitions(14) = 28;
    one_transitions(15) = 1; zero_transitions(15) = 2;
    one_transitions(16) = 29; zero_transitions(16) = 30;
    one_transitions(17) = 3; zero_transitions(17) = 4;
    one_transitions(18) = 31; zero_transitions(18) = 32;
    one_transitions(19) = 5; zero_transitions(19) = 6;
    one_transitions(20) = 33; zero_transitions(20) = 34;
    one_transitions(21) = 7; zero_transitions(21) = 8;
    one_transitions(22) = 35; zero_transitions(22) = 36;
    one_transitions(23) = 9; zero_transitions(23) = 10;
    one_transitions(24) = 37; zero_transitions(24) = 38;
    one_transitions(25) = 11; zero_transitions(25) = 12;
    one_transitions(26) = 39; zero_transitions(26) = 40;
    one_transitions(27) = 13; zero_transitions(27) = 14;
    one_transitions(28) = 1; zero_transitions(28) = 2;
    one_transitions(29) = 15; zero_transitions(29) = 16;
    one_transitions(30) = 3; zero_transitions(30) = 4;
    one_transitions(31) = 17; zero_transitions(31) = 18;
    one_transitions(32) = 5; zero_transitions(32) = 6;
    one_transitions(33) = 19; zero_transitions(33) = 20;
    one_transitions(34) = 7; zero_transitions(34) = 8;
    one_transitions(35) = 21; zero_transitions(35) = 22;
    one_transitions(36) = 9; zero_transitions(36) = 10;
    one_transitions(37) = 23; zero_transitions(37) = 24;
    one_transitions(38) = 11; zero_transitions(38) = 12;
    one_transitions(39) = 25; zero_transitions(39) = 26;
    one_transitions(40) = 13; zero_transitions(40) = 14;
end