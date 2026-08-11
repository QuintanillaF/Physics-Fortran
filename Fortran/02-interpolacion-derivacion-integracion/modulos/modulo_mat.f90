MODULE modulo_mat
        implicit none
contains

!------------------------------------------------------------------!
!                             Promedios                            !
!------------------------------------------------------------------!

SUBROUTINE promedio(vector,prom)
        !Declaro variables
        real*8,intent(in) :: vector(:)
        real*8,intent(out)::prom
        integer::n
       
        !veo el tamaño del vector y calculo el prom
        n=size(vector)
        if(n==0) then
                prom=0.0
        else
                prom=sum(vector)/real(n)
        end if

end SUBROUTINE promedio



!----------------------------------------------------------------!
!                        Minimos y Maximos                       !
!----------------------------------------------------------------!

SUBROUTINE min_max(vector,maximo,minimo)
        !Declaro
        real*8,intent(in)::vector(:)
        real*8,intent(out) :: maximo,minimo

        !tamaño y calculo
        if(size(vector)==0)then
                maximo=0.0
                minimo=0.0
        else
                maximo=maxval(vector)
                minimo=minval(vector)
        end if


end SUBROUTINE min_max

!------------------------------------------------------------!
!               Regresion lineal                             !
!------------------------------------------------------------!

SUBROUTINE regresion_lineal(x,y,a,b)
        real*8,intent(in) ::x(:),y(:)
        real*8,intent(out) :: a,b
        integer :: n
        real*8:: sx,sy,sxy,sxx

        n=size(x)
        if(n/=size(y))then
                print*,"Error: los vectores x e y tienen distinto tamaño"
                stop
        end if
        sx=sum(x)
        sy=sum(y)
        sxy=sum(x*y)
        sxx=sum(x*x)

        a=(n*sxy-sx*sy)/(n*sxx-sx*sx)
        b=(sy-a*sx)/real(n)

end SUBROUTINE regresion_lineal

!---------------------------------------------------------------!
!                Convertidor de temperatura                     !
!---------------------------------------------------------------!
SUBROUTINE convertidor_temp(identificador,input,resultado)
        implicit none
        integer :: identificador
        real*8 ::input
        real*8,intent(out) :: resultado
        !Selector

        print*, "Ingresar que tipo de conversion quiere"
        print*, "1) ºC a ºF      2) ºF a ºC"
        print*, "3) ºC a K       4) K a ºC"
        print*, "5) ºF a K       6) K a ºF"
        read(*,*) identificador

        read(*,*) input

        if(identificador ==1) then
                resultado=(input*9.0/5.0)+32
        else if (identificador ==2) then
                resultado= (input-32)*5.0/9.0
        else if (identificador ==3) then
                resultado = (input +273.15)
        else if (identificador ==4) then
                resultado=(input-273.15)
        else if (identificador ==5) then
                resultado = ((input-32)*5.0/9.0)+273.15
        else if (identificador==6) then
                resultado = ((input-273.15)*9.0/5.0)+32
        end if
end SUBROUTINE convertidor_temp

!-------------------------------------------------!
!               AjusteExponencial                 !
!-------------------------------------------------!
SUBROUTINE expFit(x,y,datasize,a0,a1)
        implicit none
        !Datos de entrada
        integer,intent(in)::datasize
        real*8,intent(in) :: x(datasize),y(datasize)

        !Datos salida
        real*8,intent(out)::a0,a1
        !Variables internas del sistema
        real*8::LnY(datasize)
        integer::i,j
        real*8::Sx,Sy,Sxx,Sxy

        do j=1,datasize
                LnY(j)=LOG(y(j))
        end do

        Sx=0
        Sy=0
        Sxx=0
        Sxy=0

        do i=1,datasize
                Sx=Sx+x(i)
                Sy=Sy+y(i)
                Sxx=Sxx+(x(i))**2
                Sxy=Sxy+(x(i)*y(i))
        end do

        !El parantesis de a0 me devuelve el Log(cte), por lo tanto le aplico una exponencial para obtener una constante como en el
        !inciso
        a0=exp((Sxx*Sy-Sxy*Sx)/(datasize*Sxx-(Sx)**2))
        !a1 es aquello que acompaña a x en la exponencial inicial
        a1=(datasize*Sxy-Sx*Sy)/(datasize*Sxx-(Sx)**2)

        end SUBROUTINE expFit

!---------------------------------------------------------!
!               Polinomios de Lagrange                    !
!---------------------------------------------------------!

SUBROUTINE lagrangePol(x_input,datasize,x,y,resultado)
        implicit none

        !Variables de entrada
        integer,intent(in)::datasize
        real*8,intent(in)::x(datasize),y(datasize),x_input

        !Variale de salida
        real*8,intent(out)::resultado
        !Variables internas de la subrutina
        real*8::suma,L(datasize)
        integer::i,j

        !Seteo valores iniciales
        suma=0.0d0
        

        do i=1,datasize
                L(i)=1.0d0 !Setep la productoria L a 1 por cada i
                do j=1,datasize
                        if(j/=i)then
                                !primer paso del polinomio
                                L(i)=L(i)*((x_input-x(j))/(x(i)-x(j)))
                        end if
                end do
                suma=suma+y(i)*L(i)
        end do

        !Asignamos el resultado
        resultado=suma

end SUBROUTINE lagrangePol

!--------------------------------------------------!
!               Polinomios de Newton               !
!--------------------------------------------------!
SUBROUTINE newtonPol(datasize,x_int,y_int,x,y,DD)
        implicit none
        !variables de entrada
        integer,intent(in)::datasize !tamaño de datos
        real*8,intent(in)::x(datasize),y(datasize) !datos
        real*8:: x_int !Punto de interpolacion
        
        !Variables de salida
        real*8,intent(out)::DD(datasize,datasize) !Matriz de diferencias dividas
        real*8::y_int !resultado de la interpol

        !Variables internas
        integer::i,j,l
        real*8::xn

        !Reviso que el punto de interpolacion este dentro de los datos
        if((x_int<minval(x)) .or. (x_int>maxval(x)))then
                print*,"Error,valor fuera de rango"
                return
        else
                !Cargamos la primer colummna de la matriz de Dif.Div con el vector y
                do i=1,datasize
                        DD(i,1)=y(i)
                end do
                !Generamos ahora las otras diferencias divididas
                do j=2,datasize
                        do i=1,datasize-j+1
                                DD(i,j)=difdiv(x(j-1+i),x(i),DD(i+1,j-1),DD(i,j-1))
                        end do
                end do
        end if

        !Ahora construimos el polinomio y calculamos el valor de Y
        y_int=DD(1,1)
        xn=1
        do j=2,datasize
                xn=xn*(x_int-x(j-1))
                y_int=y_int+dd(1,j)*xn
        end do
end SUBROUTINE newtonPol


!-----------------------------------------------------!
!                   Spline Cubicos                    !
!-----------------------------------------------------!
SUBROUTINE cubicspline(datasize,x,a,x_int,S)
      implicit none

      !Variables de entrada
      integer,intent(in)::datasize
      real*8,intent(in)::x(datasize),a(datasize),x_int

      !Variables de Spline
      real*8::h(datasize-1)
      real*8::M(datasize,datasize) !Matriz M del lado izquierdo
      real*8::c(datasize) !Vector C derecho y resultado
      real*8::b(datasize-1),d(datasize-1) !otras ctes

      !Vectores de la matriz M
      real*8::u(datasize-1),t(datasize),l(datasize-1)

      !Variables internas
      integer::i,j,q,r,n,p,k
      
      !Variables de DGESV
      integer::ipiv(datasize),info

      !Salida
      real*8,intent(out)::S

      
      !Primero con los datos de entrada, calculo h

      do i=1,datasize-1
        h(i)=x(i+1)-x(i)
      end do
      

      !Ahora construimos la matriz diagonal M y el vector B para resolver la ecuacion:M*x=C
      !El vector C ees de la forma
      c=0.0d0
      do j=2,datasize-1
        C(j)=(3.0d0/h(j))*(a(j+1)-a(j))-(3.0d0/h(j-1))*(a(j)-a(j-1))
      end do
      

      !La matriz M se puede construir a base de 3 vectores:
      !Primero la diagonal superior
      u(1)=0.0d0
      do i=2,datasize-1
        u(i)=h(i)
      end do

      !La diagonal
      t(1)=1.0d0
      t(datasize)=1.0d0
      do n=2,datasize-1
        t(n)=2.0d0*(h(n-1)+h(n))
      end do

      !Y la diagonal inferior
      l(datasize-1)=0.0d0
      do k=1,datasize-2
        l(k)=h(k)
      end do

      !Ahoraa armamos la matriz
      M=0.0d0 !Inicio con todos 0
      
      do p=1,datasize
      M(p,p)=t(p)
      if(p<datasize)then
              M(p,p+1)=u(p) !Diagonal Superior
              M(p+1,p)=l(p) !Diagonal Inferior
      end if
      end do

      
      !Resuelvo el sistema M*c=c con lapack,sobreescribe c
      !Llamo al afuncion DGESV de LAPACK
      
      call dgesv(datasize,1,M,datasize,ipiv,c,datasize,info)

      if(info==0)then !Si encontro una solucion
              !print*,"La solucion es:"
              !write(*,"((f6.2))")c !Este ya no es B,sino los resultados
      else
              print*,"DGESV fallo con la info=",info
      end if

      !Tomamos ahora a y c, y realizamos la constantes b y d

      do q=1,datasize-1
        b(q)=((a(q+1)-a(q))/(h(q)))-((h(q)*(c(q+1)+(2.0d0*c(q))))/(3.0d0))
        d(q)=(c(q+1)-c(q))/(3.0d0*h(q))
      end do


      !Por ultimo, tomamos el valor de X a interpolar y buscamos a que subindice pertence (A que polinomio lo asignaremos) y luego
      !le aplico dicho polinomio

      do r=1,datasize-1
      if (x_int >= x(r) .and. x_int <= x(r+1)) then
              !write(*,"(A20,f6.2,A3,F6.2)")"Interpolamos entre:", x(r),"y",x(r+1)
              S=a(r)+b(r)*(x_int-x(r))+c(r)*(x_int-x(r))**2+d(r)*((x_int-x(r))**3)
      end if
      end do


end SUBROUTINE cubicspline

!-------------------------------------------------------------!
!                       Derivada Central                      !
!-------------------------------------------------------------!
SUBROUTINE derivada_central(n,x,y,derivada)
        implicit none
        integer,intent(in)::n
        real(8),intent(in)::x(n),y(n)
        real(8),intent(out)::derivada(n)

        integer::i
        real(8)::h

        !Calcular el paso
        h=x(2)-x(1)

        !Dervidad central
        do i=2,n-1
                derivada(i)=(y(i+1)-y(i-1))/(2.0d0*h)
        end do

        !Uso formula de 2 puntos para los extremos
        derivada(1)=(y(2) - y(1)) / h
        derivada(n) = (y(n) - y(n-1)) / h


end SUBROUTINE derivada_central

!---------------------------------------------------------------!
!                                                               !
!                          Integrales                           !
!                                                               !
!---------------------------------------------------------------!

!---------------------------------------------------------------!
!                       Método Rectángulo                       !
!---------------------------------------------------------------!
SUBROUTINE metodo_rectangulo(n,x,f,integral)
        implicit none
        integer,intent(in)::n
        real(8),intent(in)::x(n),f(n)
        real(8),intent(out)::integral
        integer::i
        real(8)::h

        integral=0.0d0
        do i=1,n-1
                h=x(i+1)-x(i)
                integral=integral+f(i)*h
        end do

end SUBROUTINE metodo_rectangulo

!------------------------------------------------------------!
!                       Método trapezoidal                   !
!------------------------------------------------------------!
SUBROUTINE metodo_trapezoidal(n,x,f,integral)
        implicit none
        integer,intent(in)::n
        real(8),intent(in)::x(n),f(n)
        real(8),intent(out)::integral
        integer::i
        real(8)::h

        integral=0.0d0 
        do i=1,n-1
                h=x(i+1)-x(i)
                integral=integral+(h/2.0d0)*(f(i)+f(i+1))
        end do

end SUBROUTINE metodo_trapezoidal




!-------------------------------------------------------------!
!                                                             !
!                       FUNCIONES EXTERNAS                    !
!                                                             !
!-------------------------------------------------------------!

!funcion DifDiv para el de newton

real*8 function difdiv(xf,xi,yf,yi)
        implicit none
        real*8:: xf,xi,yf,yi

        difdiv=(yf-yi)/(xf-xi)
end function




end MODULE modulo_mat




