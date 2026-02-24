function sources = deriveSourceStates()
    % Number of phase states
    numPhases = 10;
    phases = 0:9; % represent indices (0 means 0*pi, 1 means 0.2pi, ..., 9 means 1.8pi)
    
    % Correlation states
    corrs = [-1, +1];
    
    % Allocate sources: 400 x 4
    sources = zeros(400,4);
    
    for state = 1:400
        % Decode state into (p1_idx, p2_idx, corr1, corr2)
        [p1, p2, c1, c2] = decodeState(state, numPhases, corrs);
        
        % Determine source phase states
        
        if c1 == -1
            src_p1 = p1;
        else
            src_p1 = mod(p1 - 7, numPhases);
        end
        
        if c2 == -1
            src_p2 = p2;
        else
            src_p2 = mod(p2 - 7, numPhases);
        end

        
        % There are 4 possible source states: all combinations of c1’, c2’ ∈ {-1,+1}
        idx = 1;
        for sc1 = corrs
            for sc2 = corrs
                sources(state, idx) = encodeState(src_p1, src_p2, sc1, sc2, numPhases, corrs);
                idx = idx + 1;
            end
        end
    end
end

function [p1, p2, c1, c2] = decodeState(state, numPhases, corrs)
    % state is 1..400
    block = ceil(state / 100); % 1..4
    corr_pairs = [-1 -1; -1 +1; +1 -1; +1 +1];
    c1 = corr_pairs(block,1);
    c2 = corr_pairs(block,2);
    
    idxWithinBlock = state - (block-1)*100; % 1..100
    p1 = floor((idxWithinBlock-1) / numPhases);
    p2 = mod(idxWithinBlock-1, numPhases);
end

function state = encodeState(p1, p2, c1, c2, numPhases, corrs)
    % Map corr combination to block
    if c1==-1 && c2==-1, block=1;
    elseif c1==-1 && c2==+1, block=2;
    elseif c1==+1 && c2==-1, block=3;
    elseif c1==+1 && c2==+1, block=4;
    end
    
    idxWithinBlock = p1*numPhases + p2 + 1; % 1..100
    state = (block-1)*100 + idxWithinBlock;
end
