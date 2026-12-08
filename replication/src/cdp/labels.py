"""Labels copied verbatim from the authors' MATLAB scripts (Example_1_constant_fundamentals.m)."""
SECTORS23 = ["Unemployment", "Food, Bev., Tob.", "Textiles", "Wood, Paper", "Petroleum, Coal", "Chemicals",
             "Plastics, Rubber", "Nonmetallic", "Metal", "Machinery", "Computer, Elect.", "Transport Mfg.",
             "Furniture Mfg.", "Trade", "Construction", "Transport Serv.", "Information", "Finance",
             "Real Estate", "Education", "Healthcare", "Hospitality", "Entert., Prof."]
# Bar-chart tick labels used by fig3.m (12 manufacturing industries) and fig3aa.m (10 non-manufacturing)
MANUF12 = ["Food, Bev., Tob.", "Textiles", "Wood, Paper", "Petroleum, Coal", "Chemicals", "Plastics, Rubber",
           "Nonmetallic", "Metal", "Machinery", "Computer, Elect.", "Transport Mfg.", "Furniture Mfg."]
NONMANUF10 = ["Whole.& Ret.", "Construction", "Transp. Serv.", "Inf. Serv.", "Finance", "Real Estate",
              "Education", "Health", "Accom. & Food", "Other Serv."]
STATES50 = ["Alabama", "Alaska", "Arizona", "Arkansas", "California", "Colorado", "Connecticut", "Delaware",
            "Florida", "Georgia", "Hawaii", "Idaho", "Illinois", "Indiana", "Iowa", "Kansas", "Kentucky",
            "Louisiana", "Maine", "Maryland", "Massachusetts", "Michigan", "Minnesota", "Mississippi",
            "Missouri", "Montana", "Nebraska", "Nevada", "New Hampshire", "New Jersey", "New Mexico",
            "New York", "North Carolina", "North Dakota", "Ohio", "Oklahoma", "Oregon", "Pennsylvania",
            "Rhode Island", "South Carolina", "South Dakota", "Tennessee", "Texas", "Utah", "Vermont",
            "Virginia", "Washington", "West Virginia", "Wisconsin", "Wyoming"]
# Panel layout of the 2x2 share figures (fig2_EX1.m / fig2_new.m / fig_diff.m):
# axes4 = Manufacturing (top-left), axes1 = Services (top-right),
# axes3 = Wholesale & Retail (bottom-left), axes2 = Construction (bottom-right)
PANELS = {"Manufacturing": "top-left", "Services": "top-right", "W & Retail": "bottom-left", "Construction": "bottom-right"}
PANEL_ORDER = ["Manufacturing", "Services", "W & Retail", "Construction"]
assert len(MANUF12) == 12 and len(NONMANUF10) == 10 and len(STATES50) == 50 and len(SECTORS23) == 23

ROW36 = ['Australia', 'Austria', 'Belgium', 'Brazil', 'Bulgaria', 'Canada', 'Cyprus', 'Czech Rep.', 'Denmark', 'Estonia', 'Finland', 'France', 'Germany', 'Greece', 'Hungary', 'India', 'Indonesia', 'Ireland', 'Italy', 'Japan', 'Korea', 'Lithuania', 'Mexico', 'Netherlands', 'Poland', 'Portugal', 'Rest of World', 'Romania', 'Russia', 'Slovakia', 'Slovenia', 'Spain', 'Sweden', 'Taiwan', 'Turkey', 'U. K.']
