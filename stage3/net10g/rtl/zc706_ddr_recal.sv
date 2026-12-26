// Host-triggered DDR3 recalibration for the ZC706 PL MIG (0x5A370206+).
//
// The MIG calibrates once, at reset, and its temperature monitor only moves read timing after
// +/-14.65 C of drift; write timing and per-bit read deskew stay as calibrated. On this board a
// calibration made ~7 C cooler than the operating die corrupts data (DQ25), so the host must be
// able to recalibrate at operating temperature (see boards/zc706/docs/ddr3_temperature_drift.md).
//
// Recalibrating means pulsing the MIG's sys_rst, which stops ui_clk and with it every clock in the
// PL design (the 10GbE clocks come from ui_clk). The pulse is therefore timed from the
// configuration oscillator (STARTUPE2 CFGMCLK, nominally 65 MHz), which keeps running.
//
//   recal_req   : level from the ui_clk domain; a rising edge starts one pulse
//   cpu_reset   : board reset button, passed through
//   sys_rst     : to the MIG (active high)
//   recal_count : pulses issued since configuration, never reset by the pulse itself
module zc706_ddr_recal #(
    parameter int PULSE_LOG2 = 17          // 2^17 CFGMCLK cycles: about 2 ms at 65 MHz
) (
    input  wire       cpu_reset,
    input  wire       recal_req,
    output wire       sys_rst,
    output wire [7:0] recal_count
);
    wire cfgmclk_raw, cfgmclk;

    STARTUPE2 #(
        .PROG_USR     ("FALSE"),
        .SIM_CCLK_FREQ(0.0)
    ) u_startup (
        .CFGCLK   (),
        .CFGMCLK  (cfgmclk_raw),
        .EOS      (),
        .PREQ     (),
        .CLK      (1'b0),
        .GSR      (1'b0),
        .GTS      (1'b0),
        .KEYCLEARB(1'b1),
        .PACK     (1'b0),
        .USRCCLKO (1'b0),
        .USRCCLKTS(1'b1),
        .USRDONEO (1'b1),
        .USRDONETS(1'b1)
    );
    BUFG u_cfgmclk_bufg (.I(cfgmclk_raw), .O(cfgmclk));

    (* ASYNC_REG = "TRUE" *) reg [2:0] req_sync = 3'd0;
    reg                  req_prev = 1'b0;
    reg                  pulse    = 1'b0;
    reg [PULSE_LOG2-1:0] pulse_cnt = '0;
    reg [7:0]            count     = 8'd0;

    always @(posedge cfgmclk) begin
        req_sync <= {req_sync[1:0], recal_req};
        req_prev <= req_sync[2];
        if (pulse) begin
            pulse_cnt <= pulse_cnt + 1'b1;
            if (&pulse_cnt)
                pulse <= 1'b0;
        end else if (req_sync[2] && !req_prev) begin
            pulse     <= 1'b1;
            pulse_cnt <= '0;
            count     <= count + 8'd1;
        end
    end

    assign sys_rst     = cpu_reset | pulse;
    assign recal_count = count;
endmodule
