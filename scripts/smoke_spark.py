"""仅检查本机 Spark SQL 启动和单机执行。"""
import os
import sys
from pathlib import Path

from pyspark.sql import SparkSession

env = Path(__file__).resolve().parents[1] / "env"
temp = env / "spark-temp"
temp.mkdir(parents=True,exist_ok=True)
os.environ["TEMP"] = str(temp)
os.environ["TMP"] = str(temp)
java = sorted((env / "java").glob("*/bin/java.exe"))
if java and not os.environ.get("JAVA_HOME"):
    os.environ["JAVA_HOME"] = str(java[-1].parent.parent)
os.environ["SPARK_LOCAL_IP"] = "127.0.0.1"
os.environ["PYSPARK_PYTHON"] = sys.executable

spark = (SparkSession.builder.master("local[2]").appName("Chen2019-stage1")
         .config("spark.ui.enabled", "false")
         .config("spark.local.dir", str(temp))
         .config("spark.sql.warehouse.dir", (env / "spark-warehouse").as_uri())
         .getOrCreate())
try:
    # 使用 Spark 生成的整数范围验证 JVM 与 SQL，不生成患者数据。
    assert spark.range(3).count() == 3
    print(f"Spark {spark.version}; {spark.sparkContext.master}; SQL count=3")
finally:
    spark.stop()
