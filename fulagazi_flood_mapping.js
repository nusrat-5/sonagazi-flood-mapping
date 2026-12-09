
/**
 * Feni District, Bangladesh — Sonagazi Upazila
 * Sentinel-1A seasonal water detection and annual statistics
 *
 * Year: 2020
 * Season: March-October
 * Satellite: Sentinel-1A, ascending IW VV
 * Monthly median VV < -17 dB
 *
 * JRC occurrence >=80% = Frequently water-covered
 * JRC occurrence <80% = Non-frequent water
 *
 * Important:
 * This is water detection, NOT a validated flood-event map.
 */

// =============================================================
// 1. SETTINGS
// =============================================================

var DISTRICT = 'Feni';
var UPAZILA = 'Sonagazi';

var YEARS = [2020];
var MAP_YEAR = 2020;

var MONTHS = [3, 4, 5, 6, 7, 8, 9, 10];

var VV_THRESHOLD = -17;
var JRC_THRESHOLD = 80;

var SCALE = 30;
var TILE_SCALE = 8;


// =============================================================
// 2. PUBLIC ADM3 BOUNDARY
// =============================================================

var boundaries = ee.FeatureCollection(
  'projects/earthengine-legacy/assets/projects/sat-io/open-datasets/geoboundaries/HPSCU-ADM3'
);

var bangladeshADM3 = boundaries.filter(
  ee.Filter.eq('shapeGroup', 'BGD')
);

var byName = bangladeshADM3.filter(
  ee.Filter.eq('shapeName', UPAZILA)
);

// Fallback if the dataset spells Sonagazi differently.
// Sonagazi Upazila centre: longitude 91.3917, latitude 22.8500.

var byPoint = bangladeshADM3.filterBounds(
  ee.Geometry.Point([91.3917, 22.8500])
);

var aoi = ee.FeatureCollection(
  ee.Algorithms.If(
    byName.size().eq(1),
    byName,
    byPoint
  )
);

print('Upazila boundary count (must be 1):', aoi.size());

print(
  'Selected public boundary name(s):',
  aoi.aggregate_array('shapeName')
);

print('Selected boundary:', aoi);

print(
  'ADM3 names containing Sona:',
  bangladeshADM3
    .filter(ee.Filter.stringContains('shapeName', 'Sona'))
    .aggregate_array('shapeName')
);

var region = aoi.geometry();

Map.centerObject(aoi, 10);


// =============================================================
// 3. SENTINEL-1A ASCENDING VV COLLECTION
// =============================================================

var s1 = ee.ImageCollection('COPERNICUS/S1_GRD')
  .filterBounds(region)
  .filter(ee.Filter.eq('platform_number', 'A'))
  .filter(ee.Filter.eq('instrumentMode', 'IW'))
  .filter(
    ee.Filter.listContains(
      'transmitterReceiverPolarisation',
      'VV'
    )
  )
  .filter(
    ee.Filter.eq('orbitProperties_pass', 'ASCENDING')
  )
  .select('VV');


// =============================================================
// 4. JRC WATER OCCURRENCE AND AREA IMAGES
// =============================================================

var jrcOccurrence = ee.Image(
  'JRC/GSW1_4/GlobalSurfaceWater'
)
.select('occurrence')
.unmask(0);

var frequentWater = jrcOccurrence.gte(JRC_THRESHOLD);

var nonFrequentWater = jrcOccurrence.lt(JRC_THRESHOLD);

var pixelArea = ee.Image.pixelArea();


function safeNumber(dictionary, key) {

  var value = dictionary.get(key);

  return ee.Number(
    ee.Algorithms.If(
      ee.Algorithms.IsEqual(value, null),
      0,
      value
    )
  );

}


// =============================================================
// 5. MONTHLY CALCULATION
// =============================================================

function makeAnnualImages(year) {

  var monthly = MONTHS.map(function(month) {

    var start = ee.Date.fromYMD(year, month, 1);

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

  var observedMonths = ic.select('valid')
    .sum()
    .unmask(0);

  var wetMonths = ic.select('water')
    .sum()
    .unmask(0);

  var complete = observedMonths.eq(MONTHS.length);

  var everWet = complete.and(wetMonths.gt(0));

  var everNonFrequent = everWet.and(nonFrequentWater);


  return {

    observedMonths: observedMonths,

    wetMonths: wetMonths,

    complete: complete,

    everWet: everWet,

    everNonFrequent: everNonFrequent

  };

}


// =============================================================
// 6. ANNUAL STATISTICS
// =============================================================

function summarizeYear(year) {

  var imgs = makeAnnualImages(year);

  var statsImage = ee.Image.cat([

    pixelArea.rename('full_m2'),

    pixelArea.updateMask(imgs.complete)
      .rename('observed_m2'),

    pixelArea.updateMask(imgs.everWet)
      .rename('ever_total_m2'),

    pixelArea.updateMask(imgs.everNonFrequent)
      .rename('ever_nonperm_m2'),

    pixelArea.multiply(imgs.wetMonths)
      .updateMask(imgs.complete)
      .rename('sum_total_area_months_m2'),

    pixelArea.multiply(imgs.wetMonths)
      .updateMask(
        imgs.complete.and(nonFrequentWater)
      )
      .rename('sum_nonperm_area_months_m2'),

    pixelArea.updateMask(frequentWater)
      .rename('jrc_frequent_water_m2')

  ]);


  var d = statsImage.reduceRegion({

    reducer: ee.Reducer.sum(),

    geometry: region,

    scale: SCALE,

    maxPixels: 1e10,

    tileScale: TILE_SCALE

  });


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


// =============================================================
// 7. CSV EXPORT
// =============================================================

var results = ee.FeatureCollection(
  YEARS.map(summarizeYear)
);

print('Annual statistics:', results);

Export.table.toDrive({

  collection: results,

  description: 'Feni_Sonagazi_2020',

  folder: 'Public_GEE_Demo_Feni',

  fileFormat: 'CSV'

});


// =============================================================
// 8. MAP VISUALIZATION FOR 2020
// =============================================================

var mapImages = makeAnnualImages(MAP_YEAR);

var frequent = frequentWater
  .selfMask()
  .clip(region);

var seasonal = mapImages.everNonFrequent
  .selfMask()
  .clip(region);

var duration = mapImages.wetMonths
  .updateMask(
    mapImages.complete
      .and(nonFrequentWater)
      .and(mapImages.wetMonths.gt(0))
  )
  .clip(region);

var incomplete = mapImages.complete
  .not()
  .selfMask()
  .clip(region);


// Grey: Full Upazila

Map.addLayer(

  ee.Image.constant(1).clip(region),

  {palette: ['D9D9D9']},

  '1. Entire Upazila (grey)',

  true,

  0.65

);


// Blue: JRC frequently water-covered

Map.addLayer(

  frequent,

  {palette: ['1565C0']},

  '2. JRC frequently water-covered (blue)',

  true

);


// Red: Potential seasonal inundation

Map.addLayer(

  seasonal,

  {palette: ['E53935']},

  '3. Potential seasonal inundation (red)',

  true

);


// Yellow to dark brown: Water duration

Map.addLayer(

  duration,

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

  '4. Water-detected months (1-8)',

  false

);


// Purple: Missing complete 8-month coverage

Map.addLayer(

  incomplete,

  {palette: ['8E7CC3']},

  '5. Missing complete 8-month coverage (optional)',

  false

);


// Black: Upazila boundary

Map.addLayer(

  aoi.style({

    color: '202020',

    fillColor: '00000000',

    width: 2

  }),

  {},

  '6. Upazila boundary',

  true

);


// =============================================================
// 9. LEGEND
// =============================================================

var legend = ui.Panel({

  style: {

    position: 'bottom-left',

    padding: '8px 12px',

    width: '260px'

  }

});


legend.add(ui.Label(

  'SONAGAZI WATER-DETECTION MAP',

  {

    fontWeight: 'bold',

    fontSize: '13px',

    margin: '0 0 5px 0'

  }

));


legend.add(ui.Label(

  'Feni | March-October ' + MAP_YEAR,

  {

    fontSize: '11px',

    margin: '0 0 8px 0'

  }

));


function legendRow(color, label) {

  var swatch = ui.Label('', {

    backgroundColor: color,

    padding: '8px',

    margin: '0 7px 4px 0'

  });

  var textLabel = ui.Label(label, {

    fontSize: '11px',

    margin: '0 0 4px 0'

  });

  legend.add(ui.Panel(

    [swatch, textLabel],

    ui.Panel.Layout.Flow('horizontal')

  ));

}


legendRow('#D9D9D9', 'Full upazila');

legendRow('#1565C0', 'JRC water occurrence >= 80%');

legendRow('#E53935', 'Non-frequent water, >= 1 month');

legendRow('#8E7CC3', 'Incomplete observation (optional)');


legend.add(ui.Label(

  'Duration layer (optional): 1-8 months',

  {

    fontWeight: 'bold',

    fontSize: '11px',

    margin: '7px 0 5px 0'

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


for (var k = 0; k < durationColors.length; k++) {

  legendRow(

    '#' + durationColors[k],

    (k + 1) + ' month(s)'

  );

}


Map.add(legend);


// =============================================================
// 10. FINAL DIAGNOSTICS
// =============================================================

print('Map year:', MAP_YEAR);

print(

  'Map-year S1A ascending VV scene count:',

  s1.filterDate(

    ee.Date.fromYMD(MAP_YEAR, 3, 1),

    ee.Date.fromYMD(MAP_YEAR, 11, 1)

  ).size()

);

print('Months analyzed:', MONTHS);

print('VV threshold:', VV_THRESHOLD);

print('JRC threshold:', JRC_THRESHOLD);

print('CSV: Open Tasks tab and click RUN.');
