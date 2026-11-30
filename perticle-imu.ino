#include <Arduino.h>
#include <SPI.h>
#include <SCH16T.h>

// ============================================================
// Teensy 4.0
// SCH16T-K01-PCB
//
// SPI:
//   MOSI = 11
//   MISO = 12
//   SCK  = 13
//   CS   = 10
//
// SCH16T-K01-PCB:
//   V3P3    -> Teensy 3.3V
//   VDDIO   -> Teensy 3.3V
//   GND     -> Teensy GND
//   DRY     -> 今回は未使用
//
// EXTRESN  -> 未接続
// TA9/TA8  -> 0
// ============================================================

#define PIN_CS      10
#define PIN_MOSI    11
#define PIN_MISO    12
#define PIN_SCK     13

// ============================================================
// Particle Filter
// ============================================================

#define PARTICLE_COUNT 100

struct Quaternion {
  float w;
  float x;
  float y;
  float z;
};

struct Particle {
  Quaternion q;

  // ジャイロバイアス [deg/s]
  float bx;
  float by;
  float bz;

  float weight;
};

Particle particles[PARTICLE_COUNT];

// ============================================================
// SCH16T
// ============================================================

SCH16T_K01 imu(SPI, PIN_CS, -1, 0);

SCH16T_raw_data rawData;
SCH16T_result imuData;

// ============================================================
// センサ設定
// ============================================================

// K01 20-bit
SCH16T_filter sensorFilter;
SCH16T_sensitivity sensorSensitivity;
SCH16T_decimation sensorDecimation;

// ============================================================
// 時間
// ============================================================

elapsedMicros sampleTimer;

const uint32_t SAMPLE_PERIOD_US = 5000;
// 5000 us = 200 Hz

uint32_t lastMicros = 0;

// ============================================================
// 物理定数
// ============================================================

const float DEG_TO_RAD2 = 0.01745329251994329577f;
const float RAD_TO_DEG2 = 57.2957795130823208768f;

const float GRAVITY = 9.80665f;

// ============================================================
// Particle Filter パラメータ
// ============================================================

// ジャイロノイズ
const float GYRO_NOISE = 0.10f;

// ジャイロバイアスランダムウォーク
const float BIAS_RANDOM_WALK = 0.0020f;

// 加速度による姿勢観測ノイズ
const float ACCEL_SIGMA = 0.10f;

// 加速度が重力から大きく外れた場合は補正を弱くする
const float ACCEL_MIN = 7.5f;
const float ACCEL_MAX = 12.0f;

// ============================================================
// 起動時ジャイロバイアス測定
// ============================================================

#define CALIBRATION_SAMPLES 400

float gyroBiasX = 0.0f;
float gyroBiasY = 0.0f;
float gyroBiasZ = 0.0f;

// ============================================================
// Quaternion
// ============================================================

Quaternion quatIdentity() {

  Quaternion q;

  q.w = 1.0f;
  q.x = 0.0f;
  q.y = 0.0f;
  q.z = 0.0f;

  return q;
}


// ------------------------------------------------------------
// Quaternion normalize
// ------------------------------------------------------------

Quaternion quatNormalize(Quaternion q) {

  float n = sqrtf(
    q.w * q.w +
    q.x * q.x +
    q.y * q.y +
    q.z * q.z
  );

  if (n < 1.0e-12f) {
    return quatIdentity();
  }

  q.w /= n;
  q.x /= n;
  q.y /= n;
  q.z /= n;

  return q;
}


// ------------------------------------------------------------
// Quaternion multiplication
// ------------------------------------------------------------

Quaternion quatMultiply(
  const Quaternion &a,
  const Quaternion &b
) {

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


// ------------------------------------------------------------
// Quaternion conjugate
// ------------------------------------------------------------

Quaternion quatConjugate(const Quaternion &q) {

  Quaternion r;

  r.w = q.w;
  r.x = -q.x;
  r.y = -q.y;
  r.z = -q.z;

  return r;
}


// ------------------------------------------------------------
// Quaternionからベクトルを回転
// ------------------------------------------------------------

void rotateVector(
  const Quaternion &q,
  float vx,
  float vy,
  float vz,
  float &ox,
  float &oy,
  float &oz
) {

  Quaternion v;

  v.w = 0.0f;
  v.x = vx;
  v.y = vy;
  v.z = vz;

  Quaternion qc = quatConjugate(q);

  Quaternion r =
    quatMultiply(
      quatMultiply(q, v),
      qc
    );

  ox = r.x;
  oy = r.y;
  oz = r.z;
}


// ------------------------------------------------------------
// World → Body
// ------------------------------------------------------------

void rotateWorldToBody(
  const Quaternion &q,
  float vx,
  float vy,
  float vz,
  float &ox,
  float &oy,
  float &oz
) {

  Quaternion qc = quatConjugate(q);

  Quaternion v;

  v.w = 0.0f;
  v.x = vx;
  v.y = vy;
  v.z = vz;

  Quaternion r =
    quatMultiply(
      quatMultiply(qc, v),
      q
    );

  ox = r.x;
  oy = r.y;
  oz = r.z;
}


// ============================================================
// QuaternionをEuler角へ
// ============================================================

void quaternionToEuler(
  const Quaternion &q,
  float &roll,
  float &pitch,
  float &yaw
) {

  // Roll
  float sinr_cosp =
    2.0f * (q.w * q.x + q.y * q.z);

  float cosr_cosp =
    1.0f -
    2.0f * (q.x * q.x + q.y * q.y);

  roll = atan2f(
    sinr_cosp,
    cosr_cosp
  );


  // Pitch
  float sinp =
    2.0f *
    (q.w * q.y - q.z * q.x);

  if (fabsf(sinp) >= 1.0f) {

    pitch =
      copysignf(
        PI / 2.0f,
        sinp
      );

  } else {

    pitch = asinf(sinp);
  }


  // Yaw
  float siny_cosp =
    2.0f *
    (q.w * q.z + q.x * q.y);

  float cosy_cosp =
    1.0f -
    2.0f *
    (q.y * q.y + q.z * q.z);

  yaw = atan2f(
    siny_cosp,
    cosy_cosp
  );


  roll *= RAD_TO_DEG2;
  pitch *= RAD_TO_DEG2;
  yaw *= RAD_TO_DEG2;
}


// ============================================================
// Euler → Quaternion
// ============================================================

Quaternion eulerToQuaternion(
  float roll,
  float pitch,
  float yaw
) {

  float cr = cosf(roll * 0.5f);
  float sr = sinf(roll * 0.5f);

  float cp = cosf(pitch * 0.5f);
  float sp = sinf(pitch * 0.5f);

  float cy = cosf(yaw * 0.5f);
  float sy = sinf(yaw * 0.5f);

  Quaternion q;

  q.w =
    cr * cp * cy +
    sr * sp * sy;

  q.x =
    sr * cp * cy -
    cr * sp * sy;

  q.y =
    cr * sp * cy +
    sr * cp * sy;

  q.z =
    cr * cp * sy -
    sr * sp * cy;

  return quatNormalize(q);
}


// ============================================================
// 高速乱数
// ============================================================

float randomGaussian() {

  // Box-Muller
  float u1 =
    (random(1, 10000) / 10000.0f);

  float u2 =
    (random(1, 10000) / 10000.0f);

  if (u1 < 0.000001f) {
    u1 = 0.000001f;
  }

  return sqrtf(-2.0f * logf(u1)) *
         cosf(TWO_PI * u2);
}


// ============================================================
// 加速度から初期Roll/Pitchを計算
// ============================================================

Quaternion initialQuaternionFromAccel(
  float ax,
  float ay,
  float az
) {

  float roll =
    atan2f(
      ay,
      az
    );

  float pitch =
    atan2f(
      -ax,
      sqrtf(
        ay * ay +
        az * az
      )
    );

  // Yawは6軸だけでは絶対値を決められない
  float yaw = 0.0f;

  return eulerToQuaternion(
    roll,
    pitch,
    yaw
  );
}


// ============================================================
// Particle初期化
// ============================================================

void initializeParticles(
  const Quaternion &initialQ
) {

  for (int i = 0; i < PARTICLE_COUNT; i++) {

    particles[i].q = initialQ;

    // 初期ジャイロバイアス
    particles[i].bx =
      gyroBiasX +
      randomGaussian() * 0.01f;

    particles[i].by =
      gyroBiasY +
      randomGaussian() * 0.01f;

    particles[i].bz =
      gyroBiasZ +
      randomGaussian() * 0.01f;

    particles[i].weight =
      1.0f / PARTICLE_COUNT;
  }
}


// ============================================================
// Particle Prediction
// ============================================================

void particlePrediction(
  float gx,
  float gy,
  float gz,
  float dt
) {

  for (int i = 0; i < PARTICLE_COUNT; i++) {

    Particle &p = particles[i];

    // --------------------------------------------
    // Bias除去
    // --------------------------------------------

    float wx =
      gx -
      p.bx;

    float wy =
      gy -
      p.by;

    float wz =
      gz -
      p.bz;


    // --------------------------------------------
    // ジャイロノイズ
    // --------------------------------------------

    wx +=
      randomGaussian() *
      GYRO_NOISE;

    wy +=
      randomGaussian() *
      GYRO_NOISE;

    wz +=
      randomGaussian() *
      GYRO_NOISE;


    // deg/s → rad/s
    wx *= DEG_TO_RAD2;
    wy *= DEG_TO_RAD2;
    wz *= DEG_TO_RAD2;


    // --------------------------------------------
    // 回転角
    // --------------------------------------------

    float angle =
      sqrtf(
        wx * wx +
        wy * wy +
        wz * wz
      ) * dt;


    Quaternion dq;


    if (angle < 1.0e-8f) {

      dq.w = 1.0f;
      dq.x = 0.0f;
      dq.y = 0.0f;
      dq.z = 0.0f;

    } else {

      float omega =
        sqrtf(
          wx * wx +
          wy * wy +
          wz * wz
        );

      float half =
        angle * 0.5f;

      float s =
        sinf(half) / omega;

      dq.w =
        cosf(half);

      dq.x =
        wx * s;

      dq.y =
        wy * s;

      dq.z =
        wz * s;
    }


    // --------------------------------------------
    // Quaternion更新
    // --------------------------------------------

    p.q =
      quatMultiply(
        p.q,
        dq
      );

    p.q =
      quatNormalize(p.q);


    // --------------------------------------------
    // Bias random walk
    // --------------------------------------------

    p.bx +=
      randomGaussian() *
      BIAS_RANDOM_WALK *
      sqrtf(dt);

    p.by +=
      randomGaussian() *
      BIAS_RANDOM_WALK *
      sqrtf(dt);

    p.bz +=
      randomGaussian() *
      BIAS_RANDOM_WALK *
      sqrtf(dt);
  }
}


// ============================================================
// Measurement Update
//
// 加速度方向と予測重力方向を比較
// ============================================================

void particleMeasurementUpdate(
  float ax,
  float ay,
  float az
) {

  float accelNorm =
    sqrtf(
      ax * ax +
      ay * ay +
      az * az
    );


  if (accelNorm < 0.001f) {
    return;
  }


  // --------------------------------------------
  // 動加速度が強い場合
  // --------------------------------------------

  float accelReliability = 1.0f;

  if (
    accelNorm < ACCEL_MIN ||
    accelNorm > ACCEL_MAX
  ) {

    // 完全には捨てず弱くする
    accelReliability = 0.05f;
  }


  // 正規化
  ax /= accelNorm;
  ay /= accelNorm;
  az /= accelNorm;


  float totalWeight = 0.0f;


  // --------------------------------------------
  // 各Particleの尤度
  // --------------------------------------------

  for (int i = 0; i < PARTICLE_COUNT; i++) {

    Particle &p = particles[i];


    // Worldの重力方向
    // このコードでは +Z を重力基準とする
    float gx = 0.0f;
    float gy = 0.0f;
    float gz = 1.0f;


    // World → Body
    float px;
    float py;
    float pz;

    rotateWorldToBody(
      p.q,
      gx,
      gy,
      gz,
      px,
      py,
      pz
    );


    // --------------------------------------------
    // 加速度との内積
    // --------------------------------------------

    float dot =
      ax * px +
      ay * py +
      az * pz;


    // -1～1
    if (dot > 1.0f) {
      dot = 1.0f;
    }

    if (dot < -1.0f) {
      dot = -1.0f;
    }


    // --------------------------------------------
    // 角度誤差をcosから近似
    //
    // acos()を使わないので高速
    // --------------------------------------------

    float error =
      1.0f - dot;


    float sigma2 =
      ACCEL_SIGMA *
      ACCEL_SIGMA;


    float likelihood =
      expf(
        -(error * error) /
        (2.0f * sigma2)
      );


    // 動いている場合は加速度観測を弱める
    likelihood =
      (1.0f - accelReliability) *
      1.0f +
      accelReliability *
      likelihood;


    p.weight =
      likelihood;


    totalWeight +=
      p.weight;
  }


  // --------------------------------------------
  // 正規化
  // --------------------------------------------

  if (totalWeight < 1.0e-12f) {

    float w =
      1.0f /
      PARTICLE_COUNT;

    for (int i = 0; i < PARTICLE_COUNT; i++) {
      particles[i].weight = w;
    }

  } else {

    for (int i = 0; i < PARTICLE_COUNT; i++) {

      particles[i].weight /=
        totalWeight;
    }
  }
}


// ============================================================
// Particleの加重平均Quaternion
// ============================================================

Quaternion estimateQuaternion() {

  Quaternion q;

  q.w = 0.0f;
  q.x = 0.0f;
  q.y = 0.0f;
  q.z = 0.0f;


  // 基準Quaternion
  Quaternion reference =
    particles[0].q;


  for (int i = 0; i < PARTICLE_COUNT; i++) {

    Quaternion p =
      particles[i].q;


    // Quaternionはqと-qが同じ姿勢
    // 半球を揃える
    float dot =
      reference.w * p.w +
      reference.x * p.x +
      reference.y * p.y +
      reference.z * p.z;


    if (dot < 0.0f) {

      p.w = -p.w;
      p.x = -p.x;
      p.y = -p.y;
      p.z = -p.z;
    }


    q.w +=
      particles[i].weight *
      p.w;

    q.x +=
      particles[i].weight *
      p.x;

    q.y +=
      particles[i].weight *
      p.y;

    q.z +=
      particles[i].weight *
      p.z;
  }


  return quatNormalize(q);
}


// ============================================================
// Systematic Resampling
// ============================================================

void systematicResample() {

  Particle newParticles[PARTICLE_COUNT];


  float step =
    1.0f /
    PARTICLE_COUNT;

  float r =
    random(1, 10000) /
    10000.0f *
    step;


  float cumulative =
    particles[0].weight;

  int index = 0;


  for (int i = 0; i < PARTICLE_COUNT; i++) {

    float u =
      r +
      i * step;


    while (
      u > cumulative &&
      index < PARTICLE_COUNT - 1
    ) {

      index++;

      cumulative +=
        particles[index].weight;
    }


    newParticles[i] =
      particles[index];
  }


  float uniformWeight =
    1.0f /
    PARTICLE_COUNT;


  for (int i = 0; i < PARTICLE_COUNT; i++) {

    particles[i] =
      newParticles[i];

    particles[i].weight =
      uniformWeight;
  }
}


// ============================================================
// SCH16T読み取り
// ============================================================

bool readSCH16T() {

  imu.getData(
    &rawData
  );

  imu.convertData(
    &rawData,
    &imuData
  );


  if (rawData.frame_error) {
    return false;
  }

  return true;
}


// ============================================================
// ジャイロバイアス測定
// ============================================================

void calibrateGyro() {

  Serial.println();
  Serial.println(
    "================================"
  );

  Serial.println(
    "Gyro calibration"
  );

  Serial.println(
    "Keep SCH16T completely still."
  );

  Serial.println(
    "================================"
  );


  delay(1000);


  double sumX = 0.0;
  double sumY = 0.0;
  double sumZ = 0.0;


  int validSamples = 0;


  for (
    int i = 0;
    i < CALIBRATION_SAMPLES;
    i++
  ) {

    if (readSCH16T()) {

      sumX +=
        imuData.Rate1[0];

      sumY +=
        imuData.Rate1[1];

      sumZ +=
        imuData.Rate1[2];

      validSamples++;
    }


    delayMicroseconds(
      SAMPLE_PERIOD_US
    );


    if (
      i % 50 == 0
    ) {

      Serial.print(
        "."
      );
    }
  }


  if (validSamples > 0) {

    gyroBiasX =
      sumX /
      validSamples;

    gyroBiasY =
      sumY /
      validSamples;

    gyroBiasZ =
      sumZ /
      validSamples;
  }


  Serial.println();

  Serial.print(
    "Gyro Bias X = "
  );
  Serial.println(
    gyroBiasX,
    6
  );

  Serial.print(
    "Gyro Bias Y = "
  );
  Serial.println(
    gyroBiasY,
    6
  );

  Serial.print(
    "Gyro Bias Z = "
  );
  Serial.println(
    gyroBiasZ,
    6
  );

  Serial.println(
    "Calibration complete."
  );

  Serial.println();
}


// ============================================================
// 初期姿勢取得
// ============================================================

Quaternion getInitialQuaternion() {

  float ax = 0.0f;
  float ay = 0.0f;
  float az = 1.0f;


  // 数回読んで平均
  const int N = 50;

  float sx = 0.0f;
  float sy = 0.0f;
  float sz = 0.0f;

  int count = 0;


  for (int i = 0; i < N; i++) {

    if (readSCH16T()) {

      sx += imuData.Acc1[0];
      sy += imuData.Acc1[1];
      sz += imuData.Acc1[2];

      count++;
    }

    delay(5);
  }


  if (count > 0) {

    ax = sx / count;
    ay = sy / count;
    az = sz / count;
  }


  Serial.println(
    "Initial acceleration:"
  );

  Serial.print("AX = ");
  Serial.println(ax, 4);

  Serial.print("AY = ");
  Serial.println(ay, 4);

  Serial.print("AZ = ");
  Serial.println(az, 4);


  return initialQuaternionFromAccel(
    ax,
    ay,
    az
  );
}


// ============================================================
// setup
// ============================================================

void setup() {

  Serial.begin(115200);

  delay(1000);


  Serial.println();
  Serial.println(
    "=========================================="
  );

  Serial.println(
    "Teensy 4.0 + SCH16T-K01"
  );

  Serial.println(
    "High-Speed 6-Axis Particle Filter"
  );

  Serial.println(
    "=========================================="
  );


  // ----------------------------------------------------------
  // SPI
  // ----------------------------------------------------------

  SPI.begin();


  // ----------------------------------------------------------
  // CS
  // ----------------------------------------------------------

  pinMode(
    PIN_CS,
    OUTPUT
  );

  digitalWrite(
    PIN_CS,
    HIGH
  );


  // ----------------------------------------------------------
  // Sensor filter
  // ----------------------------------------------------------

  sensorFilter.Rate12 =
    235;

  sensorFilter.Acc12 =
    235;

  sensorFilter.Acc3 =
    235;


  // ----------------------------------------------------------
  // K01 sensitivity
  //
  // 20-bit
  // Gyro: 1600 LSB/(deg/s)
  // Acc : 3200 LSB/(m/s^2)
  // ----------------------------------------------------------

  sensorSensitivity.Rate1 =
    1600;

  sensorSensitivity.Rate2 =
    1600;

  sensorSensitivity.Acc1 =
    3200;

  sensorSensitivity.Acc2 =
    3200;

  sensorSensitivity.Acc3 =
    3200;


  // ----------------------------------------------------------
  // Decimation
  //
  // 今回はgetData()を使用するため
  // DRY_SYNC用ではない
  // ----------------------------------------------------------

  sensorDecimation.Rate2 =
    2;

  sensorDecimation.Acc2 =
    2;


  // ----------------------------------------------------------
  // SCH16T開始
  //
  // DRY = false
  // ----------------------------------------------------------
  
int  init_status = SCH16T_ERR_OTHER;

  while (init_status != SCH16T_OK)
    {
        init_status = imu.begin(
      sensorFilter,
      sensorSensitivity,
      sensorDecimation,
      false
    );
        Serial.println(init_status);
        if (init_status != SCH16T_OK) {
            Serial.println("ERROR");
            delay(1000);
        }
    }


  Serial.println(
    "SCH16T initialized."
  );


  // ----------------------------------------------------------
  // Serial高速化
  // ----------------------------------------------------------

  Serial.begin(1000000);


  // ----------------------------------------------------------
  // 乱数初期化
  // ----------------------------------------------------------

  randomSeed(
    micros()
  );


  // ----------------------------------------------------------
  // ジャイロバイアス測定
  // ----------------------------------------------------------

  calibrateGyro();


  // ----------------------------------------------------------
  // 初期姿勢
  // ----------------------------------------------------------

  Quaternion initialQ =
    getInitialQuaternion();


  // ----------------------------------------------------------
  // Particle初期化
  // ----------------------------------------------------------

  initializeParticles(
    initialQ
  );


  Serial.println();

  Serial.println(
    "Particle Filter ready."
  );

  Serial.println(
    "Sample rate = 200 Hz"
  );

  Serial.println(
    "Particle count = 100"
  );

  Serial.println();


  lastMicros =
    micros();

  sampleTimer =
    0;
}


// ============================================================
// loop
// ============================================================

void loop() {

  // ==========================================================
  // 200 Hz固定
  // ==========================================================

  if (
    sampleTimer <
    SAMPLE_PERIOD_US
  ) {

    return;
  }


  sampleTimer -=
    SAMPLE_PERIOD_US;


  // ==========================================================
  // dt
  // ==========================================================

  uint32_t now =
    micros();

  float dt =
    (now - lastMicros) *
    0.000001f;

  lastMicros =
    now;


  // 異常なdtを防止
  if (dt <= 0.0f) {
    dt =
      0.005f;
  }

  if (dt > 0.02f) {
    dt =
      0.005f;
  }


  // ==========================================================
  // SCH16T読み取り
  // ==========================================================

  if (!readSCH16T()) {

    return;
  }


  // ==========================================================
  // Gyro
  // ==========================================================

  float gx =
    imuData.Rate1[0];

  float gy =
    imuData.Rate1[1];

  float gz =
    imuData.Rate1[2];


  // ==========================================================
  // Accel
  // ==========================================================

  float ax =
    imuData.Acc1[0];

  float ay =
    imuData.Acc1[1];

  float az =
    imuData.Acc1[2];


  // ==========================================================
  // Particle Prediction
  // ==========================================================

  particlePrediction(
    gx,
    gy,
    gz,
    dt
  );


  // ==========================================================
  // 加速度Measurement Update
  // ==========================================================

  particleMeasurementUpdate(
    ax,
    ay,
    az
  );


  // ==========================================================
  // 推定Quaternion
  // ==========================================================

  Quaternion estimatedQ =
    estimateQuaternion();


  // ==========================================================
  // 推定値を全Particleへ反映
  //
  // Particle Filterの数値発散を防ぐ
  // ==========================================================

  float blend =
    0.08f;


  for (int i = 0; i < PARTICLE_COUNT; i++) {

    Quaternion q =
      particles[i].q;


    // Quaternion符号を揃える
    float dot =
      estimatedQ.w * q.w +
      estimatedQ.x * q.x +
      estimatedQ.y * q.y +
      estimatedQ.z * q.z;


    if (dot < 0.0f) {

      q.w = -q.w;
      q.x = -q.x;
      q.y = -q.y;
      q.z = -q.z;
    }


    q.w =
      q.w * (1.0f - blend) +
      estimatedQ.w * blend;

    q.x =
      q.x * (1.0f - blend) +
      estimatedQ.x * blend;

    q.y =
      q.y * (1.0f - blend) +
      estimatedQ.y * blend;

    q.z =
      q.z * (1.0f - blend) +
      estimatedQ.z * blend;


    particles[i].q =
      quatNormalize(q);
  }


  // ==========================================================
  // Resampling
  // ==========================================================

  systematicResample();


  // ==========================================================
  // 最終姿勢
  // ==========================================================

  Quaternion qFinal =
    estimateQuaternion();


  float roll;
  float pitch;
  float yaw;


  quaternionToEuler(
    qFinal,
    roll,
    pitch,
    yaw
  );


  // ==========================================================
  // 表示
  //
  // Serial 1 Mbps
  // 20 Hz程度に制限
  // ==========================================================

  static uint32_t printCounter =
    0;

  printCounter++;


  if (
    printCounter >= 10
  ) {

    printCounter = 0;


    Serial.print(
      "Roll: "
    );

    Serial.print(
      roll,
      2
    );


    Serial.print(
      "  Pitch: "
    );

    Serial.print(
      pitch,
      2
    );


    Serial.print(
      "  Yaw: "
    );

    Serial.print(
      yaw,
      2
    );


    Serial.print(
      "  | Acc: "
    );

    Serial.print(
      sqrtf(
        ax * ax +
        ay * ay +
        az * az
      ),
      2
    );


    Serial.print(
      "  | dt: "
    );

    Serial.println(
      dt * 1000.0f,
      3
    );
  }
}
