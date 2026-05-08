#!/bin/bash

# DMD外显子跳跃治疗分析工具部署脚本

echo "开始部署DMD外显子跳跃治疗分析工具..."

# 1. 更新系统
echo "更新系统包..."
sudo apt update && sudo apt upgrade -y

# 2. 安装依赖
echo "安装必要的系统依赖..."
sudo apt install -y python3 python3-pip python3-venv git curl

# 3. 创建项目目录
echo "创建项目目录..."
mkdir -p /opt/dmd-analysis
cd /opt/dmd-analysis

# 4. 克隆项目（如果使用Git）
# echo "克隆项目代码..."
# git clone <your-repo-url> .

# 5. 创建虚拟环境
echo "创建Python虚拟环境..."
python3 -m venv venv

# 6. 激活虚拟环境
echo "激活虚拟环境..."
source venv/bin/activate

# 7. 安装Python依赖
echo "安装Python依赖..."
pip install --upgrade pip
pip install -r requirements.txt

# 8. 复制必要的文件（如果手动上传）
echo "提示：请将以下文件上传到 /opt/dmd-analysis 目录："
echo "- index.html"
echo "- app.py"
echo "- DMD_ASO_skipping_del_domain_patient.py"
echo "- DMD_AA_positions.fa"
echo "- DMD_NM_004006_pro.fa"
echo "- interproscan.sh"
echo "- requirements.txt"

# 9. 创建InterProScan输出目录
echo "创建InterProScan输出目录..."
mkdir -p interpro_out

# 10. 配置防火墙
echo "配置防火墙..."
sudo ufw allow 5000/tcp
sudo ufw reload

# 11. 启动应用
echo "启动应用..."
# 使用nohup在后台运行
nohup python app.py > app.log 2>&1 &

# 12. 检查应用状态
echo "检查应用状态..."
sleep 3
if pgrep -f "python app.py" > /dev/null; then
    echo "✅ 应用已成功启动！"
    echo "访问地址: http://$(hostname -I | awk '{print $1}'):5000"
else
    echo "❌ 应用启动失败，请检查app.log日志"
fi

echo "部署完成！"
