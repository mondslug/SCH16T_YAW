#include <Arduino.h>
#include <SPI.h>
#include <SCH16T.h>

float gx_offset = 0.0;
float gy_offset = 0.0;
float gz_offset = 0.0;

float gyo_b = 0.0;

float ax_offset = 0.0;
float ay_offset = 0.0;
float az_offset = 0.0;

int f = 0;

float acc_add_x = 0.0;
float acc_add_y = 0.0;
float acc_add_z = 0.0;

boolean init_flag = false;

// ============================================================
// Teensy 4.0 + Murata SCH16T-K01-PCB
//
// 6-axis Particle Filter
//
//   Gyroscope     -> Quaternion prediction
//   Accelerometer -> Gravity-vector measurement update
//
// State:
//
//   quaternion q0,q1,q2,q3
//   gyro bias bx,by,bz
//
// Output:
//
//   Roll
//   Pitch
//   Yaw
//
// DRY_SYNC interrupt is used for data timing.
// ============================================================


// ============================================================
// Pin configuration
// ============================================================

const int PIN_CS  = 10;
const int PIN_DRY = 6;


// ============================================================
// SCH16T
// ============================================================

SCH16T_K01 imu(
  SPI,
  PIN_CS,
  -1,       // EXTRESN not connected
  0         // TA9:TA8 = 00
);


// ============================================================
// Particle Filter
// ============================================================

const int NUM_PARTICLES = 100;


// ============================================================
// Quaternion
//
// q0 = w
// q1 = x
// q2 = y
// q3 = z
// ============================================================

struct Quaternion
{
  float w;
  float x;
  float y;
  float z;
};


// ============================================================
// Particle
// ============================================================

struct Particle
{
  Quaternion q;

  float biasX;
  float biasY;
  float biasZ;

  float weight;
};


Particle particles[NUM_PARTICLES];


// ============================================================
// Sensor data
// ============================================================

// deg/s
volatile float gyroX = 0.0f;
volatile float gyroY = 0.0f;
volatile float gyroZ = 0.0f;

// m/s^2
volatile float accelX = 0.0f;
volatile float accelY = 0.0f;
volatile float accelZ = 0.0f;


// ============================================================
// DRY flag
// ============================================================

volatile bool dataReady = false;


// ============================================================
// Estimated quaternion
// ============================================================

Quaternion estimatedQ;


// ============================================================
// Estimated Euler angles
// ============================================================

float rollDeg  = 0.0f;
float pitchDeg = 0.0f;
float yawDeg   = 0.0f;


// ============================================================
// Time
// ============================================================

uint32_t previousMicros = 0;


// ============================================================
// DRY interrupt
// ============================================================

void imuDataReadyISR()
{
  dataReady = true;
}


// ============================================================
// Quaternion normalize
// ============================================================

void normalizeQuaternion(
  Quaternion &q)
{
  float n =
    sqrtf(
      q.w * q.w +
      q.x * q.x +
      q.y * q.y +
      q.z * q.z
    );

  if (n < 0.000001f)
  {
    q.w = 1.0f;
    q.x = 0.0f;
    q.y = 0.0f;
    q.z = 0.0f;
    return;
  }

  q.w /= n;
  q.x /= n;
  q.y /= n;
  q.z /= n;
}


// ============================================================
// Quaternion multiplication
// ============================================================

Quaternion quaternionMultiply(
  const Quaternion &a,
  const Quaternion &b)
{
  Quaternion r;

  r.w =
    a.w * b.w -
    a.x * b.x -
    a.y * b.y -
    a.z * b.z;

  r.x =
    a.w * b.x +
    a.x * b.w +
    a.y * b.z -
    a.z * b.y;

  r.y =
    a.w * b.y -
    a.x * b.z +
    a.y * b.w +
    a.z * b.x;

  r.z =
    a.w * b.z +
    a.x * b.y -
    a.y * b.x +
    a.z * b.w;

  return r;
}


// ============================================================
// Quaternion from gyro angular velocity
//
// gyro is rad/s
// dt is seconds
// ============================================================

Quaternion gyroDeltaQuaternion(
  float wx,
  float wy,
  float wz,
  float dt)
{
  float magnitude =
    sqrtf(
      wx * wx +
      wy * wy +
      wz * wz
    );

  Quaternion dq;

  if (magnitude < 0.0000001f)
  {
    dq.w = 1.0f;
    dq.x = 0.0f;
    dq.y = 0.0f;
    dq.z = 0.0f;

    return dq;
  }

  float angle =
    magnitude * dt;

  float halfAngle =
    angle * 0.5f;

  float s =
    sinf(halfAngle) /
    magnitude;

  dq.w =
    cosf(halfAngle);

  dq.x =
    wx * s;

  dq.y =
    wy * s;

  dq.z =
    wz * s;

  return dq;
}


// ============================================================
// Rotate vector by quaternion
//
// v_world = q * v_body * q^-1
// ============================================================

void rotateVector(
  const Quaternion &q,
  float vx,
  float vy,
  float vz,
  float &rx,
  float &ry,
  float &rz)
{
  float qx = q.x;
  float qy = q.y;
  float qz = q.z;
  float qw = q.w;

  // q * v
  float ix =
    qw * vx +
    qy * vz -
    qz * vy;

  float iy =
    qw * vy +
    qz * vx -
    qx * vz;

  float iz =
    qw * vz +
    qx * vy -
    qy * vx;

  float iw =
    -qx * vx -
    qy * vy -
    qz * vz;


  // result * q^-1
  rx =
    ix * qw +
    iw * -qx +
    iy * -qz -
    iz * -qy;

  ry =
    iy * qw +
    iw * -qy +
    iz * -qx -
    ix * -qz;

  rz =
    iz * qw +
    iw * -qz +
    ix * -qy -
    iy * -qx;
}


// ============================================================
// Gaussian random number
//
// Box-Muller
// ============================================================

float gaussianRandom()
{
  float u1 =
    (float)random(1, 10000)
    / 10000.0f;

  float u2 =
    (float)random(1, 10000)
    / 10000.0f;

  if (u1 < 0.000001f)
    u1 = 0.000001f;

  return
    sqrtf(-2.0f * logf(u1)) *
    cosf(2.0f * PI * u2);
}


// ============================================================
// Initialize particles
// ============================================================

void initializeParticles()
{
  for (int i = 0;
       i < NUM_PARTICLES;
       i++)
  {
    particles[i].q.w = 1.0f;
    particles[i].q.x = 0.0f;
    particles[i].q.y = 0.0f;
    particles[i].q.z = 0.0f;

    particles[i].biasX = 0.0f;
    particles[i].biasY = 0.0f;
    particles[i].biasZ = 0.0f;

    particles[i].weight =
      1.0f /
      (float)NUM_PARTICLES;
  }


  estimatedQ.w = 1.0f;
  estimatedQ.x = 0.0f;
  estimatedQ.y = 0.0f;
  estimatedQ.z = 0.0f;
}


// ============================================================
// Read SCH16T
//
// DRY interrupt has occurred before this function.
// ============================================================

bool readSCH16T()
{
  SCH16T_raw_data raw;
  SCH16T_result result;


  // IMPORTANT:
  //
  // DRY enabled -> read decimated output
  //
  imu.getDataDecimated(&raw);


  if (raw.frame_error)
  {
    //return false;
  }


  imu.convertDataDecimated(
    &raw,
    &result
  );


  // ----------------------------------------------------------
  // Gyroscope
  // ----------------------------------------------------------

  gyroX =
    (result.Rate2[0] - gx_offset);

  gyroY =
    (result.Rate2[1] - gy_offset);

  gyroZ =
    (result.Rate2[2] - gz_offset);


  // ----------------------------------------------------------
  // Accelerometer
  // ----------------------------------------------------------

  accelX =
    result.Acc2[0];

  accelY =
    result.Acc2[1];

  accelZ =
    result.Acc2[2];


  return true;
}


// ============================================================
// Prediction
//
// Quaternion + gyro bias
// ============================================================

void particlePrediction(
  float dt)
{
  for (int i = 0;
       i < NUM_PARTICLES;
       i++)
  {
    // --------------------------------------------------------
    // Remove estimated gyro bias
    // --------------------------------------------------------

    float wx =
      gyroX -
      particles[i].biasX;

    float wy =
      gyroY -
      particles[i].biasY;

    float wz =
      gyroZ -
      particles[i].biasZ;


    // --------------------------------------------------------
    // Add gyro process noise
    //
    // deg/s
    // --------------------------------------------------------

    wx +=
      gaussianRandom() *
      0.015f;

    wy +=
      gaussianRandom() *
      0.015f;

    wz +=
      gaussianRandom() *
      0.015f;


    // --------------------------------------------------------
    // deg/s -> rad/s
    // --------------------------------------------------------

    wx *= PI / 180.0f;
    wy *= PI / 180.0f;
    wz *= PI / 180.0f;


    // --------------------------------------------------------
    // Quaternion delta
    // --------------------------------------------------------

    Quaternion dq =
      gyroDeltaQuaternion(
        wx,
        wy,
        wz,
        dt
      );


    // --------------------------------------------------------
    // Apply rotation
    // --------------------------------------------------------

    particles[i].q =
      quaternionMultiply(
        particles[i].q,
        dq
      );


    normalizeQuaternion(
      particles[i].q
    );


    // --------------------------------------------------------
    // Gyro bias random walk
    // --------------------------------------------------------

    particles[i].biasX +=
      gaussianRandom() *
      0.00005f;

    particles[i].biasY +=
      gaussianRandom() *
      0.00005f;

    particles[i].biasZ +=
      gaussianRandom() *
      0.00005f;
  }
}


// ============================================================
// Measurement update
//
// Accelerometer measures gravity direction.
//
// Yaw cannot be observed from gravity.
// ============================================================

void particleMeasurementUpdate()
{
  float ax = accelX;
  float ay = accelY;
  float az = accelZ;


  // ----------------------------------------------------------
  // Normalize acceleration
  // ----------------------------------------------------------

  float magnitude =
    sqrtf(
      ax * ax +
      ay * ay +
      az * az
    );


  if (magnitude < 0.1f)
    return;


  ax /= magnitude;
  ay /= magnitude;
  az /= magnitude;


  // ----------------------------------------------------------
  // Check whether acceleration is close to 1G
  // ----------------------------------------------------------

  const float G =
    9.80665f;

  float accelerationError =
    fabsf(
      magnitude - G
    );


  // ----------------------------------------------------------
  // Dynamic-motion rejection
  // ----------------------------------------------------------

  float measurementSigma;


  if (accelerationError < 0.3f)
  {
    measurementSigma = 0.08f;
  }
  else if (accelerationError < 1.0f)
  {
    measurementSigma = 0.20f;
  }
  else
  {
    measurementSigma = 0.60f;
  }


  // ----------------------------------------------------------
  // Expected gravity vector for each particle
  // ----------------------------------------------------------

  for (int i = 0;
       i < NUM_PARTICLES;
       i++)
  {
    float gx;
    float gy;
    float gz;


    // World gravity vector.
    //
    // Coordinate convention:
    //
    // gravity = (0,0,1)
    //
    rotateVector(
      particles[i].q,
      0.0f,
      0.0f,
      1.0f,
      gx,
      gy,
      gz
    );


    // --------------------------------------------------------
    // Compare predicted gravity with measured gravity
    // --------------------------------------------------------

    float dot =
      gx * ax +
      gy * ay +
      gz * az;


    // Clamp
    if (dot > 1.0f)
      dot = 1.0f;

    if (dot < -1.0f)
      dot = -1.0f;


    float angleError =
      acosf(dot);


    // --------------------------------------------------------
    // Likelihood
    // --------------------------------------------------------

    float probability =
      expf(
        -(angleError *
          angleError)
        /
        (2.0f *
         measurementSigma *
         measurementSigma)
      );


    particles[i].weight =
      probability +
      0.000001f;
  }


  normalizeWeights();
}


// ============================================================
// Normalize weights
// ============================================================

void normalizeWeights()
{
  float total = 0.0f;


  for (int i = 0;
       i < NUM_PARTICLES;
       i++)
  {
    total +=
      particles[i].weight;
  }


  if (total <= 0.0f)
  {
    for (int i = 0;
         i < NUM_PARTICLES;
         i++)
    {
      particles[i].weight =
        1.0f /
        (float)NUM_PARTICLES;
    }

    return;
  }


  for (int i = 0;
       i < NUM_PARTICLES;
       i++)
  {
    particles[i].weight /=
      total;
  }
}


// ============================================================
// Estimate quaternion
//
// Weighted quaternion average.
// ============================================================

void estimateQuaternion()
{
  float w = 0.0f;
  float x = 0.0f;
  float y = 0.0f;
  float z = 0.0f;


  for (int i = 0;
       i < NUM_PARTICLES;
       i++)
  {
    Quaternion q =
      particles[i].q;


    // Quaternion q and -q represent
    // the same orientation.
    //
    // Keep all quaternions in the same hemisphere.

    float dot =
      q.w * estimatedQ.w +
      q.x * estimatedQ.x +
      q.y * estimatedQ.y +
      q.z * estimatedQ.z;


    if (dot < 0.0f)
    {
      q.w = -q.w;
      q.x = -q.x;
      q.y = -q.y;
      q.z = -q.z;
    }


    w +=
      q.w *
      particles[i].weight;

    x +=
      q.x *
      particles[i].weight;

    y +=
      q.y *
      particles[i].weight;

    z +=
      q.z *
      particles[i].weight;
  }


  estimatedQ.w = w;
  estimatedQ.x = x;
  estimatedQ.y = y;
  estimatedQ.z = z;


  normalizeQuaternion(
    estimatedQ
  );
}


// ============================================================
// Systematic resampling
// ============================================================

void particleResample()
{
  Particle newParticles[
    NUM_PARTICLES
  ];


  float step =
    1.0f /
    (float)NUM_PARTICLES;


  float u =
    ((float)random(0, 10000)
     / 10000.0f)
    * step;


  float cumulative =
    particles[0].weight;


  int index = 0;


  for (int i = 0;
       i < NUM_PARTICLES;
       i++)
  {
    float position =
      u +
      i * step;


    while (
      position > cumulative &&
      index < NUM_PARTICLES - 1
    )
    {
      index++;

      cumulative +=
        particles[index].weight;
    }


    newParticles[i] =
      particles[index];


    newParticles[i].weight =
      1.0f /
      (float)NUM_PARTICLES;
  }


  for (int i = 0;
       i < NUM_PARTICLES;
       i++)
  {
    particles[i] =
      newParticles[i];
  }
}


// ============================================================
// Quaternion -> Euler
//
// Result: degrees
// ============================================================

void quaternionToEuler(
  const Quaternion &q,
  float &roll,
  float &pitch,
  float &yaw)
{
  // ----------------------------------------------------------
  // Roll
  // ----------------------------------------------------------

  float sinr =
    2.0f *
    (q.w * q.x +
     q.y * q.z);

  float cosr =
    1.0f -
    2.0f *
    (q.x * q.x +
     q.y * q.y);

  roll =
    atan2f(
      sinr,
      cosr
    );


  // ----------------------------------------------------------
  // Pitch
  // ----------------------------------------------------------

  float sinp =
    2.0f *
    (q.w * q.y -
     q.z * q.x);


  if (fabsf(sinp) >= 1.0f)
  {
    pitch =
      copysignf(
        PI / 2.0f,
        sinp
      );
  }
  else
  {
    pitch =
      asinf(sinp);
  }


  // ----------------------------------------------------------
  // Yaw
  // ----------------------------------------------------------

  float siny =
    2.0f *
    (q.w * q.z +
     q.x * q.y);

  float cosy =
    1.0f -
    2.0f *
    (q.y * q.y +
     q.z * q.z);

  yaw =
    atan2f(
      siny,
      cosy
    );


  // ----------------------------------------------------------
  // radians -> degrees
  // ----------------------------------------------------------

  roll *=
    180.0f / PI;

  pitch *=
    180.0f / PI;

  yaw *=
    180.0f / PI;

  if (yaw < 0) {
  yaw += 360.0;
}

    
}


// ============================================================
// Setup
// ============================================================

void setup()
{
  
  
  delay(1000);
  Serial.begin(115200);
  delay(1000);
  Serial4.begin(115200);
  delay(1000);


  #define EXTRESN_PIN 8
  #define CS_PIN 10
  #define MOSI_PIN 11
  #define MISO_PIN 12
  #define SCK_PIN 13

  digitalWrite(EXTRESN_PIN, HIGH);
  digitalWrite(CS_PIN, HIGH);
  pinMode(EXTRESN_PIN, OUTPUT);
  pinMode(CS_PIN, OUTPUT);
  pinMode(MOSI_PIN, OUTPUT);
  pinMode(MISO_PIN, INPUT);
  pinMode(SCK_PIN, OUTPUT);


  // ----------------------------------------------------------
  // Random seed
  // ----------------------------------------------------------

  randomSeed(
    micros()
  );


  // ----------------------------------------------------------
  // SPI
  // ----------------------------------------------------------

   //SPI.beginTransaction(SPISettings(4000000, MSBFIRST, SPI_MODE0));
  SPI.begin();
  //SPI.setBitOrder(MSBFIRST);
  //SPI.setDataMode(0);
  
  delay(1000);

  // ----------------------------------------------------------
  // DRY input
  // ----------------------------------------------------------

  pinMode(
    PIN_DRY,
    INPUT
  );


  // ----------------------------------------------------------
  // SCH16T filter
  // ----------------------------------------------------------

  SCH16T_filter filter;


  // Gyro
  filter.Rate12 = 68;


  // Accel
  filter.Acc12 = 68;


  // Aux accel
  filter.Acc3 = 68;


  // ----------------------------------------------------------
  // K01 sensitivity
  //
  // 20-bit
  // ----------------------------------------------------------

  SCH16T_sensitivity sensitivity;


  sensitivity.Rate1 = 1600;
  sensitivity.Rate2 = 1600;
  //1600


  sensitivity.Acc1 = 3200;
  sensitivity.Acc2 = 3200;
  sensitivity.Acc3 = 3200;


  // ----------------------------------------------------------
  // Decimation
  //
  // Rate2 and Acc2:
  //
  // 68 Hz / 4
  //
  // approximately 17 Hz
  //
  // For this filter we want faster updates.
  // Therefore use 2.
  // ----------------------------------------------------------

  SCH16T_decimation decimation;


  decimation.Rate2 = 2;
  decimation.Acc2 = 2;


  // ----------------------------------------------------------
  // Start SCH16T
  //
  // DRY enabled
  // ----------------------------------------------------------

  int  init_status = SCH16T_ERR_OTHER;



  while (init_status != SCH16T_OK)
    {
      init_status = 
      imu.begin(
      filter,
      sensitivity,
      decimation,
      true
    );
        Serial.println(init_status);
        if (init_status != SCH16T_OK) {
            Serial.println("ERROR");
            Serial4.println("ERROR;");
            delay(1000);
        }
    }


  Serial.println(
    "SCH16T initialized."
  );

  SCH16T_raw_data raw;
  SCH16T_result result;


  

  for (int i = 0; i < 1000; i++) {
      imu.getData(&raw);
      imu.convertData(&raw, &result);
      gx_offset = gx_offset + result.Rate1[SCH16T_AXIS_X];
      gy_offset = gy_offset + result.Rate1[SCH16T_AXIS_Y];
      gz_offset = gz_offset + result.Rate1[SCH16T_AXIS_Z];
      
      delay(1);
    }
    gx_offset = gx_offset/1000;
    gy_offset = gy_offset/1000;
    gz_offset = gz_offset/1000;

  

  // ----------------------------------------------------------
  // DRY interrupt
  // ----------------------------------------------------------

  /*attachInterrupt(
    digitalPinToInterrupt(PIN_DRY),
    imuDataReadyISR,
    RISING
  );
  */


  // ----------------------------------------------------------
  // Particle initialization
  // ----------------------------------------------------------

  initializeParticles();


  // ----------------------------------------------------------
  // Timer
  // ----------------------------------------------------------

  previousMicros =
    micros();


  Serial.println();
  Serial.println(
    "======================================"
  );

  Serial.println(
    "Teensy 4.0 + SCH16T-K01"
  );

  Serial.println(
    "Quaternion Particle Filter"
  );

  Serial.println(
    "DRY_SYNC enabled"
  );

  Serial.println(
    "======================================"
  );

  Serial.println();
}


// ============================================================
// Loop
// ============================================================

void loop()
{
  // ----------------------------------------------------------
  // Wait for DRY
  // ----------------------------------------------------------

  /*if (!dataReady)
  {
    return;
  }


  // ----------------------------------------------------------
  // Clear flag
  // ----------------------------------------------------------

  noInterrupts();

  dataReady = false;

  interrupts();


  // ----------------------------------------------------------
  // Read sensor
  // ----------------------------------------------------------

  if (!readSCH16T())
  {
    Serial.println(
      "SCH16T frame error"
    );

    return;
  }*/

  //readSCH16T();
  

  // ----------------------------------------------------------
  // dt
  // ----------------------------------------------------------

  uint32_t now =
    micros();


  float dt =
    (float)(
      now -
      previousMicros
    ) * 0.000001f;


  previousMicros =
    now;


    readSCH16T();
    


  // ----------------------------------------------------------
  // Reject abnormal dt
  // ----------------------------------------------------------

  if (dt <= 0.0f ||
      dt > 0.2f)
  {
    return;
  }


  // ----------------------------------------------------------
  // Particle Filter
  // ----------------------------------------------------------

  particlePrediction(
    dt
  );


  particleMeasurementUpdate();


  estimateQuaternion();


  particleResample();


  quaternionToEuler(
    estimatedQ,
    rollDeg,
    pitchDeg,
    yawDeg
  );

  //g acc xyz

  const float G = 9.80665f;

  if (init_flag == false) {
    
    ax_offset += accelX + G * sin(radians(pitchDeg));

    ay_offset += accelY - G * sin(radians(rollDeg)) * cos(radians(pitchDeg));

    f++;
    Serial.println(f);

    if (f == 1000) {

      ax_offset = ax_offset / 1000;
      
      ay_offset = ay_offset / 1000;
      
      init_flag = true;
    }
    
  }
  else {

    acc_add_x = accelX + G * sin(radians(pitchDeg)) - ax_offset ;

    acc_add_y += accelY - G * sin(radians(rollDeg)) * cos(radians(pitchDeg)) - ay_offset;
    
  }

  
  

  gyo_b = yawDeg * 360 / 350;
  if (gyo_b > 360) gyo_b = gyo_b - 360;


  // ----------------------------------------------------------
  // Serial output
  //
  // 20 Hz approximately
  // ----------------------------------------------------------

  static uint32_t lastPrint =
    0;


  if (
    millis() -
    lastPrint >= 100
  )
  {
    Serial.print(acc_add_x);
    Serial.print(",");
    Serial.print(-10);
    Serial.print(",");
    Serial.println(10);

    /*Serial4.print(
      //yawDeg,
      gyo_b,
      3
    );
    Serial4.println(",;");
    
    
    lastPrint =
      millis();

    Serial.print(
      yawDeg,
      //gyo_b,
      3
    );
    Serial.print("   ");
     Serial.println(
      gyo_b,
      3
    );
    */
    
    /*Serial.print(
      "R="
    );

    Serial.print(
      rollDeg,
      3
    );


    Serial.print(
      "  P="
    );

    Serial.print(
      pitchDeg,
      3
    );


    Serial.print(
      "  Y="
    );

    Serial.print(
      yawDeg,
      3
    );


    Serial.print(
      "  | G="
    );

    Serial.print(
      gyroX,
      2
    );

    Serial.print(",");

    Serial.print(
      gyroY,
      2
    );

    Serial.print(",");

    Serial.print(
      gyroZ,
      2
    );


    Serial.print(
      "  | A="
    );

    Serial.print(
      accelX,
      2
    );

    Serial.print(",");

    Serial.print(
      accelY,
      2
    );

    Serial.print(",");

    Serial.println(
      accelZ,
      2
    );*/
  }

  delayMicroseconds(100);
  
}
