// One bundled-data mailbox per direction between independent 200 MHz clocks.
// The source holds each bus through acknowledgement. The MIG can accept
// write data before its command. Never assert a command a second time.
`default_nettype none
module ssa_mig_bridge #(parameter bit PIPE=0) (
    input wire clk,rst,ui_clk,ui_rst,calibrated,
    input wire [11:0] temperature,
    input wire [7:0] recal_count,
    input wire req,wr,hold_reads,
    input wire [15:0] line,
    input wire [255:0] payload,
    output logic ack,bad,
    output logic [255:0] result,
    output logic [31:0] thermal,
    output wire ready,
    output wire [27:0] app_addr,
    output wire [2:0] app_cmd,
    output wire app_en,app_wdf_wren,
    output wire [511:0] app_wdf_data,
    input wire app_rdy,app_wdf_rdy,app_rd_data_valid,app_rd_data_end,
    input wire [511:0] app_rd_data
);
    (* ASYNC_REG="TRUE" *) logic [2:0] cal_sync=0,req_sync=0,ack_sync=0;
    (* ASYNC_REG="TRUE" *) logic [7:0] count_meta,count_ui;
    (* ASYNC_REG="TRUE" *) logic [2:0] sample_sync=0,taken_sync=0;
    logic [11:0] baseline;
    logic [31:0] snapshot;
    logic sampled=0,taken=0,seen=0;
    // Capture once per calibration. Transfer a coherent temperature pair.
    always_ff @(posedge ui_clk) begin
        count_meta <= recal_count;
        count_ui <= count_meta;
        taken_sync <= {taken_sync[1:0],taken};
        if (ui_rst || !calibrated) begin
            seen <= 0;
            sampled <= 0;
        end else begin
            if (!seen && temperature!=0) begin
                baseline <= temperature;
                seen <= 1;
            end
            if (taken_sync[2]) sampled <= 0;
            else if (!sampled && seen) begin
                snapshot <= {count_ui,baseline,temperature};
                sampled <= 1;
            end
        end
    end
    always_ff @(posedge clk) begin
        cal_sync <= {cal_sync[1:0],calibrated && !ui_rst};
        sample_sync <= {sample_sync[1:0],sampled};
        taken <= sample_sync[2];
        if (rst || !cal_sync[2]) thermal <= 0;
        else if (sample_sync[2] && !taken) thermal <= snapshot;
    end
    assign ready = cal_sync[2] && |thermal[23:12];

    // Each 64-byte line stores a 32-byte payload and a rotated, inverted
    // copy tagged with the line address. The copies use different DQ pins.
    function automatic [255:0] check_bits(input [255:0] v,input [15:0] a);
        check_bits = ~{v[248:0],v[255:249]} ^ {240'd0,a};
    endfunction
    // The lane reserves at most seven credits (four through v21). The two
    // eight-entry rings therefore never wrap onto an unconsumed slot.
    // Writes use the original mailbox and never overlap reads. Only Gray
    // pointers cross independently. Hold addresses through completion and
    // retire checked responses in MIG order. Recalibration occurs idle,
    // so retain matching pointers while ui_clk stops and restarts.
    wire read_en,read_ack,read_bad;
    wire [15:0] read_line;
    wire [255:0] read_result;
    if (PIPE) begin : stream
        function automatic [2:0] gray(input [2:0] n);
            gray = n ^ (n>>1);
        endfunction
        logic [2:0] push=0,issue=0,receive_idx=0,publish=0,pop=0;
        // Keep all three Gray bits registered, including the MSB that
        // would otherwise be merged with the binary pointer by synthesis.
        (* DONT_TOUCH="TRUE" *) logic [2:0] pushed=0,published=0;
        (* ASYNC_REG="TRUE" *) logic [2:0] req_meta=0,req_ui=0,res_meta=0,res_clk=0;
        (* ram_style="distributed" *) logic [15:0] lines [8];
        (* ram_style="distributed" *) logic [256:0] replies [8];
        logic [15:0] cmd_line;
        logic cmd_valid=0;
        assign read_en = cmd_valid && calibrated && !ui_rst;
        assign read_line = cmd_line;
        // A read may replay a proposal from any slot. Two consecutive
        // responses can target the same counts bank (slot modulo four),
        // whose burst occupies four cycles. Pace retirement, not issue.
        logic [1:0] gap=0;
        assign read_ack = !hold_reads && gap==0 && res_clk!=gray(pop);
        assign {read_bad,read_result} = replies[pop];
        always_ff @(posedge clk) begin
            res_meta <= published;
            res_clk <= res_meta;
            if (req && !wr) begin
                lines[push] <= line;
                push <= push+1'b1;
                pushed <= gray(push+3'd1);
            end
            if (read_ack) begin
                pop <= pop+1'b1;
                gap <= 3;
            end else if (gap!=0) gap <= gap-1'b1;
        end
        logic v0=0,v1=0;
        logic [255:0] checked_data;
        logic [7:0] mismatch_q;
        logic [511:0] beat;
        logic [15:0] tag;
        logic short_line;
        wire [255:0] difference = beat[511:256] ^ check_bits(beat[255:0],tag);
        always_ff @(posedge ui_clk) begin
            req_meta <= pushed;
            req_ui <= req_meta;
            if (!cmd_valid || (read_en && app_rdy)) begin
                cmd_valid <= req_ui!=gray(issue);
                cmd_line <= lines[issue];
                if (req_ui!=gray(issue)) issue <= issue+1'b1;
            end
            v0 <= app_rd_data_valid && calibrated && !ui_rst;
            if (app_rd_data_valid && calibrated && !ui_rst) begin
                beat <= app_rd_data;
                tag <= lines[receive_idx];
                short_line <= !app_rd_data_end;
                receive_idx <= receive_idx+1'b1;
            end
            v1 <= v0;
            checked_data <= beat[255:0];
            for (int i=0;i<8;i++)
                mismatch_q[i] <= short_line || |difference[32*i +: 32];
            if (v1) begin
                replies[publish] <= {|mismatch_q,checked_data};
                publish <= publish+1'b1;
                published <= gray(publish+3'd1);
            end
        end
    end else begin
        assign {read_en,read_line,read_ack,read_bad,read_result} = '0;
    end

    logic [15:0] src_addr;
    logic [255:0] src_data,reply;
    logic src_wr,pending,send=0,answered=0,corrupt;
    always_ff @(posedge clk) begin
        ack_sync <= {ack_sync[1:0],answered};
        ack <= 0;
        if (rst) begin
            send <= 0;
            pending <= 0;
        end else begin
            if (req && (!PIPE || wr)) begin
                src_addr <= line;
                src_wr <= wr;
                src_data <= payload;
                pending <= 1;
            end
            if (pending && !ack_sync[2]) begin
                send <= 1;
                pending <= 0;
            end
            if (read_ack) begin
                result <= read_result;
                bad <= read_bad;
                ack <= 1;
            end
            if (send && ack_sync[2]) begin
                send <= 0;
                result <= reply;
                bad <= corrupt;
                ack <= 1;
            end
        end
    end

    typedef enum logic [2:0] {IDLE,DATA,CMD,READ_DATA,VERIFY,FINISH,HOLD} state_t;
    state_t state;
    logic [15:0] address;
    logic writing;
    logic [255:0] data,mirror;
    logic [7:0] mismatch;
    assign app_addr = {9'd0,read_en ? read_line : address,3'b000};
    assign app_cmd = !read_en && writing ? 3'b000 : 3'b001;
    assign app_en = read_en || state==CMD;
    assign app_wdf_wren = state==DATA;
    assign app_wdf_data = {check_bits(data,address),data};
    wire [255:0] diff = mirror ^ check_bits(reply,address);
    always_ff @(posedge ui_clk) begin
        req_sync <= {req_sync[1:0],send};
        if (ui_rst || !calibrated) begin
            answered <= 0;
            state <= IDLE;
        end else case (state)
            IDLE: if (req_sync[2]) begin
                address <= src_addr;
                writing <= src_wr;
                data <= src_data;
                corrupt <= 0;
                state <= src_wr ? DATA : CMD;
            end
            DATA: if (app_wdf_rdy) state <= CMD;
            CMD: if (app_rdy) state <= writing ? FINISH : READ_DATA;
            READ_DATA: if (app_rd_data_valid) begin
                {mirror,reply} <= app_rd_data;
                corrupt <= !app_rd_data_end;
                state <= VERIFY;
            end
            VERIFY: begin
                for (int i=0;i<8;i++) mismatch[i] <= |diff[32*i +: 32];
                state <= FINISH;
            end
            FINISH: begin
                if (!writing) corrupt <= corrupt || |mismatch;
                answered <= 1;
                state <= HOLD;
            end
            HOLD: if (!req_sync[2]) begin answered <= 0; state <= IDLE; end
            default: state <= IDLE;
        endcase
    end
endmodule
`default_nettype wire
