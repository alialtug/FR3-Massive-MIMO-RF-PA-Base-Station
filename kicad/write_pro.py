import json
pro = {
 "board": {"design_settings": {
   "defaults": {"copper_line_width": 0.2, "copper_text_size_h": 1.0, "copper_text_size_v": 1.0, "copper_text_thickness": 0.15,
                "other_line_width": 0.1, "silk_line_width": 0.1, "silk_text_size_h": 0.6, "silk_text_size_v": 0.6, "silk_text_thickness": 0.1},
   "rules": {"min_clearance": 0.15, "min_connection": 0.1, "min_copper_edge_clearance": 0.2, "min_hole_clearance": 0.2,
             "min_hole_to_hole": 0.25, "min_microvia_diameter": 0.2, "min_microvia_drill": 0.1, "min_resolved_spokes": 1,
             "min_silk_clearance": 0.0, "min_text_height": 0.3, "min_text_thickness": 0.05, "min_through_hole_diameter": 0.2,
             "min_track_width": 0.1, "min_via_annular_width": 0.1, "min_via_diameter": 0.4, "solder_mask_to_copper_clearance": 0.0,
             "use_height_for_length_calcs": True},
   "rule_severities": {"isolated_copper": "ignore", "lib_footprint_issues": "ignore", "lib_footprint_mismatch": "ignore",
                       "silk_overlap": "ignore", "silk_over_copper": "ignore", "footprint_type_mismatch": "ignore",
                       "solder_mask_bridge": "ignore", "padstack": "ignore", "starved_thermal": "ignore",
                       "text_height": "ignore", "text_thickness": "ignore", "courtyards_overlap": "ignore",
                       "missing_courtyard": "ignore", "track_dangling": "ignore", "via_dangling": "ignore", "unconnected_items": "error", "clearance": "error", "shorting_items": "error"},
   "track_widths": [0.0, 0.2, 0.4], "via_dimensions": [{"diameter": 0.0, "drill": 0.0}, {"diameter": 0.45, "drill": 0.2}, {"diameter": 0.6, "drill": 0.3}],
   "zones_allow_external_fillets": False}},
 "meta": {"filename": "ee433_tile.kicad_pro", "version": 1},
 "net_settings": {"classes": [{"name": "Default", "clearance": 0.15, "track_width": 0.2, "via_diameter": 0.45, "via_drill": 0.2,
                               "microvia_diameter": 0.3, "microvia_drill": 0.1, "diff_pair_gap": 0.25, "diff_pair_width": 0.2,
                               "line_style": 0, "wire_width": 6, "bus_width": 12, "pcb_color": "rgba(0, 0, 0, 0.000)", "schematic_color": "rgba(0, 0, 0, 0.000)", "priority": 2147483647}],
                  "meta": {"version": 3}},
 "pcbnew": {"page_layout_descr_file": ""},
 "sheets": [], "text_variables": {}}
json.dump(pro, open('kicad/ee433_tile.kicad_pro', 'w'), indent=2)
