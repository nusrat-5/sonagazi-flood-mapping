
/***************************************************************
 FULGAZI - FULL UPAZILA AREA AND ANNUAL INUNDATION DURATION

 District: Feni, Bangladesh
 Year: 2020
 Season: March-October

 SATELLITE:
 Sentinel-1A
 VV polarization
 Ascending orbit
 Monthly median VV < -17 dB

 WATER CLASSIFICATION:
 JRC occurrence >=80% = Frequently water-covered
 JRC occurrence <80%  = Non-frequent water

 MAP:
 Grey       = Full Upazila
 Blue       = JRC Frequent Water
 Red        = Potential Seasonal Inundation
 Yellow-Red = Number of detected water months (1-8)

 STATISTICS:
 Full Upazila area as denominator.
 Annual average monthly inundated area.
 Annual water-detected months.

 IMPORTANT:
 Water detection is not independently validated flood extent.
***************************************************************/


// ============================================================
// 1. SETTINGS
// ============================================================

Map.clear();

var DISTRICT = 'Feni';
var UPAZILA = 'Fulgazi';

var YEARS = [2020];
var MAP_YEAR = 2020;

var MONTHS = [3, 4, 5, 6, 7, 8, 9, 10];

var VV_THRESHOLD = -17;
var JRC_THRESHOLD = 80;

var SCALE = 30;
var TILE_SCALE = 8;


// ============================================================
// 2. FULGAZI UPAZILA BOUNDARY
// PUBLIC GEOboundaries ADM3
// ============================================================

var boundaries = ee.FeatureCollection(
  'projects/earthengine-legacy/assets/projects/sat-io/open-datasets/geoboundaries/HPSCU-ADM3'
);

var bangladeshADM3 = boundaries.filter(
  ee.Filter.eq('shapeGroup', 'BGD')
);

var byName = bangladeshADM3.filter(
  ee.Filter.eq('shapeName', UPAZILA)
);

// Fallback location
var fulgaziPoint = ee.Geometry.Point([
  91.4333,
  23.1333
]);

var byPoint = bangladeshADM3.filterBounds(
  fulgaziPoint
);

var aoi = ee.FeatureCollection(
  ee.Algorithms.If(
    byName.size().eq(1),
    byName,
    byPoint
  )
);

var region = aoi.geometry();

print('Fulgazi boundary count (expect 1):', aoi.size());

print(
  'Selected boundary name:',
  aoi.aggregate_array('shapeName')
);

Map.centerObject(aoi, 10);


// ============================================================
// 3. SENTINEL-1A ASCENDING VV
// ============================================================

var s1 = ee.ImageCollection('COPERNICUS/S1_GRD')
  .filterBounds(region)
  .filter(
    ee.Filter.eq('platform_number', 'A')
  )
  .filter(
    ee.Filter.eq('instrumentMode', 'IW')
  )
  .filter(
    ee.Filter.listContains(
      'transmitterReceiverPolarisation',
      'VV'
    )
  )
  .filter(
    ee.Filter.eq(
      'orbitProperties_pass',
      'ASCENDING'
    )
  )
  .select('VV');


// ============================================================
// 4. JRC WATER OCCURRENCE
// ============================================================

var jrcOccurrence = ee.Image(
  'JRC/GSW1_4/GlobalSurfaceWater'
)
.select('occurrence')
.unmask(0);

var permanentMask = jrcOccurrence.gte(
  JRC_THRESHOLD
);

var nonPermanent = jrcOccurrence.lt(
  JRC_THRESHOLD
);

var area = ee.Image.pixelArea();


// ============================================================
// 5. SAFE NUMBER FUNCTION
// ============================================================

function safeNumber(dict, key) {

  var value = dict.get(key);

  return ee.Number(
    ee.Algorithms.If(
      ee.Algorithms.IsEqual(value, null),
      0,
      value
    )
  );

}


// ============================================================
// 6. MONTHLY WATER DETECTION FUNCTION
// ============================================================

function makeAnnualImages(year) {

  var monthly = MONTHS.map(function(month) {

    var start = ee.Date.fromYMD(
      year,
      month,
      1
    );

    var scenes = s1.filterDate(
      start,
      start.advance(1, 'month')
    );

    var emptyVV = ee.Image.constant(0)
      .rename('VV')
      .updateMask(ee.Image.constant(0));

    var medianVV = ee.Image(
      ee.Algorithms.If(
        scenes.size().gt(0),
        scenes.median(),
        emptyVV
      )
    );

    var observed = medianVV.mask()
      .unmask(0)
      .gt(0);

    var water = medianVV.lt(VV_THRESHOLD)
      .rename('water')
      .updateMask(observed);

    var valid = ee.Image.constant(1)
      .rename('valid')
      .updateMask(observed);

    return water.addBands(valid);

  });


  var ic = ee.ImageCollection.fromImages(monthly);


  // Number of observed months

  var observedMonths = ic.select('valid')
    .sum()
    .unmask(0);


  // Number of water-detected months

  var wetMonths = ic.select('water')
    .sum()
    .unmask(0);


  // Require valid observations in all 8 months

  var complete = observedMonths.eq(
    MONTHS.length
  );


  // Water detected at least once

  var everWet = complete.and(
    wetMonths.gt(0)
  );


  // Exclude frequently water-covered pixels

  var everNonPermanent = everWet.and(
    nonPermanent
  );


  return {

    observedMonths: observedMonths,

    wetMonths: wetMonths,

    complete: complete,

    everWet: everWet,

    everNonPermanent: everNonPermanent

  };

}


// ============================================================
// 7. ANNUAL STATISTICS
// ============================================================

function summarizeYear(year) {

  var imgs = makeAnnualImages(year);


  var statsImage = ee.Image.cat([

    area.rename('full_m2'),

    area.updateMask(imgs.complete)
      .rename('observed_m2'),

    area.updateMask(imgs.everWet)
      .rename('ever_total_m2'),

    area.updateMask(imgs.everNonPermanent)
      .rename('ever_nonperm_m2'),

    area.multiply(imgs.wetMonths)
      .updateMask(imgs.complete)
      .rename('sum_total_area_months_m2'),

    area.multiply(imgs.wetMonths)
      .updateMask(
        imgs.complete.and(nonPermanent)
      )
      .rename('sum_nonperm_area_months_m2'),

    area.updateMask(permanentMask)
      .rename('jrc_frequent_water_m2')

  ]);


  var d = statsImage.reduceRegion({

    reducer: ee.Reducer.sum(),

    geometry: region,

    scale: SCALE,

    maxPixels: 1e10,

    tileScale: TILE_SCALE

  });


  // Extract values

  var total = safeNumber(d, 'full_m2');

  var observed = safeNumber(d, 'observed_m2');

  var everTotal = safeNumber(d, 'ever_total_m2');

  var everNonPerm = safeNumber(d, 'ever_nonperm_m2');

  var totalAreaMonths = safeNumber(
    d,
    'sum_total_area_months_m2'
  );

  var nonPermAreaMonths = safeNumber(
    d,
    'sum_nonperm_area_months_m2'
  );

  var jrcArea = safeNumber(
    d,
    'jrc_frequent_water_m2'
  );


  // Output statistics

  return ee.Feature(null, {

    District: DISTRICT,

    Upazila: UPAZILA,

    Year: year,

    Season: 'March-October',

    Months_Analyzed: MONTHS.length,

    VV_Threshold_dB: VV_THRESHOLD,

    JRC_NonPermanent_Exclusion:
      '>=80% (secondary metric only)',

    Scenes_Total: s1.filterDate(
      ee.Date.fromYMD(year, 3, 1),
      ee.Date.fromYMD(year, 11, 1)
    ).size(),

    Full_Upazila_Area_km2:
      total.divide(1e6),

    Complete_8_Month_Observed_Area_km2:
      observed.divide(1e6),

    Complete_Coverage_Pct_of_Full:
      ee.Algorithms.If(
        total.gt(0),
        observed.divide(total).multiply(100),
        null
      ),

    JRC_Frequent_Water_Area_km2:
      jrcArea.divide(1e6),

    Ever_Detected_Water_km2:
      everTotal.divide(1e6),

    Ever_Detected_Water_Pct_of_Full:
      ee.Algorithms.If(
        total.gt(0),
        everTotal.divide(total).multiply(100),
        null
      ),

    Ever_NonPermanent_Water_km2:
      everNonPerm.divide(1e6),

    Ever_NonPermanent_Water_Pct_of_Full:
      ee.Algorithms.If(
        total.gt(0),
        everNonPerm.divide(total).multiply(100),
        null
      ),

    Annual_Avg_Monthly_NonPerm_Inundated_Area_km2:
      nonPermAreaMonths
        .divide(MONTHS.length)
        .divide(1e6),

    Annual_Avg_Monthly_NonPerm_Inundated_Pct_of_Full:
      ee.Algorithms.If(
        total.gt(0),
        nonPermAreaMonths
          .divide(MONTHS.length)
          .divide(total)
          .multiply(100),
        null
      ),

    Annual_Mean_Wet_Months_All_Observed_Pixels:
      ee.Algorithms.If(
        observed.gt(0),
        totalAreaMonths.divide(observed),
        null
      ),

    Annual_Mean_Wet_Months_Among_Wet_Pixels:
      ee.Algorithms.If(
        everTotal.gt(0),
        totalAreaMonths.divide(everTotal),
        null
      ),

    Annual_Mean_NonPermanent_Wet_Months_All_Observed_Pixels:
      ee.Algorithms.If(
        observed.gt(0),
        nonPermAreaMonths.divide(observed),
        null
      )

  });

}


// ============================================================
// 8. GENERATE ANNUAL CSV
// ============================================================

var results = ee.FeatureCollection(
  YEARS.map(summarizeYear)
);

print('Selected years:', YEARS);

print('Annual statistics:', results);


Export.table.toDrive({

  collection: results,

  description: 'Fulgazi_2020_MarOct_Flood_Analysis',

  folder: 'Feni_Fulgazi_2020',

  fileFormat: 'CSV'

});


// ============================================================
// 9. GENERATE 2020 FLOOD MAP
// ============================================================

var mapImages = makeAnnualImages(MAP_YEAR);


// Layer 1: Entire Upazila

var fullUpazila = ee.Image.constant(1)
  .clip(region);


// Layer 2: JRC Frequent Water

var frequentWater = permanentMask
  .selfMask()
  .clip(region);


// Layer 3: Potential Seasonal Inundation

var seasonalFlood = mapImages.everNonPermanent
  .selfMask()
  .clip(region);


// Layer 4: Water Detection Duration

var floodDuration = mapImages.wetMonths
  .updateMask(
    mapImages.complete
      .and(nonPermanent)
      .and(mapImages.wetMonths.gt(0))
  )
  .clip(region);


// ============================================================
// 10. MAP LAYERS
// ============================================================

// GREY: Full Upazila

Map.addLayer(

  fullUpazila,

  {
    palette: ['D9D9D9']
  },

  '1. Full Fulgazi Upazila',

  true,

  0.55

);


// BLUE: JRC Frequent Water

Map.addLayer(

  frequentWater,

  {
    palette: ['1565C0']
  },

  '2. JRC Frequent Water (>=80%)',

  true

);


// RED: Potential Seasonal Inundation

Map.addLayer(

  seasonalFlood,

  {
    palette: ['E53935']
  },

  '3. Potential Seasonal Inundation',

  true

);


// YELLOW TO DARK RED: Detected Months

Map.addLayer(

  floodDuration,

  {

    min: 1,

    max: 8,

    palette: [

      'FFF7BC',

      'FEE391',

      'FEC44F',

      'FE9929',

      'EC7014',

      'CC4C02',

      '993404',

      '662506'

    ]

  },

  '4. Detected Water Months (1-8)',

  false

);


// BLACK: Boundary

Map.addLayer(

  aoi.style({

    color: '202020',

    fillColor: '00000000',

    width: 2

  }),

  {},

  '5. Fulgazi Upazila Boundary',

  true

);


// ============================================================
// 11. MAP LEGEND
// ============================================================

var legend = ui.Panel({

  style: {

    position: 'bottom-left',

    padding: '10px 14px',

    width: '260px'

  }

});


legend.add(ui.Label(

  'FULGAZI FLOOD MAP',

  {

    fontWeight: 'bold',

    fontSize: '15px',

    margin: '0 0 5px 0'

  }

));


legend.add(ui.Label(

  'Feni | March-October ' + MAP_YEAR,

  {

    fontSize: '12px',

    margin: '0 0 8px 0'

  }

));


function addLegendRow(color, label) {

  var colorBox = ui.Label('', {

    backgroundColor: color,

    padding: '9px',

    margin: '0 8px 5px 0'

  });

  var description = ui.Label(label, {

    margin: '0 0 5px 0',

    fontSize: '11px'

  });

  legend.add(ui.Panel(

    [colorBox, description],

    ui.Panel.Layout.Flow('horizontal')

  ));

}


addLegendRow('#D9D9D9', 'Full Upazila');

addLegendRow('#1565C0', 'JRC Frequent Water');

addLegendRow('#E53935', 'Potential Seasonal Inundation');


legend.add(ui.Label(

  'Water-detected months (optional layer)',

  {

    fontWeight: 'bold',

    fontSize: '11px',

    margin: '8px 0 5px 0'

  }

));


var durationColors = [

  'FFF7BC',

  'FEE391',

  'FEC44F',

  'FE9929',

  'EC7014',

  'CC4C02',

  '993404',

  '662506'

];


for (var i = 0; i < durationColors.length; i++) {

  addLegendRow(

    '#' + durationColors[i],

    (i + 1) + ' detected month(s)'

  );

}


Map.add(legend);


// ============================================================
// 12. MONTHLY SCENE COUNT DIAGNOSTICS
// ============================================================

var monthlySceneCounts = ee.FeatureCollection(

  MONTHS.map(function(month) {

    var start = ee.Date.fromYMD(
      MAP_YEAR,
      month,
      1
    );

    return ee.Feature(null, {

      Month: month,

      Scene_Count: s1.filterDate(
        start,
        start.advance(1, 'month')
      ).size()

    });

  })

);


print('Monthly Sentinel-1A scene counts:', monthlySceneCounts);

print('Map year:', MAP_YEAR);

print('Months analyzed:', MONTHS);

print('VV threshold:', VV_THRESHOLD);

print('JRC threshold:', JRC_THRESHOLD);

print('Map generation completed.');

print('CSV export available in Tasks tab.');

